"""Database-wide counts and charts, shared with the exact heatmap search."""
from itertools import product
from math import log1p

import altair as alt
import duckdb
import pandas as pd

BASES = ("A", "C", "G", "U")
PAIRS = tuple(f"{a}-{b}" for a, b in product(BASES, repeat=2))
EDGES = ("WW", "WH", "WS", "HH", "HS", "SS")
FAMILIES = tuple(f"{orientation}{edges}" for edges in EDGES
                 for orientation in ("c", "t")) + ("Unidentified",)
# Explicit sequential palettes keep the same count scale across every theme.
PALETTES = {
    "Original (teal)": ("#26384a", "#2c7592", "#2DD4BF", "#EBF5B0"),
    "Viridis": ("#440154", "#31688e", "#35b779", "#fde725"),
    "Cividis": ("#00204c", "#575d6d", "#a29d73", "#fee838"),
    "Inferno": ("#000004", "#781c6d", "#ed6925", "#fcffa4"),
    "Blue": ("#14213d", "#235d9f", "#66b6e6", "#ecf8ff"),
    "Purple": ("#24113d", "#733b9d", "#c98de2", "#f9e8fc"),
}
DEFAULT_PALETTE = next(iter(PALETTES))
LW_REFERENCE = "https://doi.org/10.1017/S1355838201002515"

METHODS = ("X-ray crystallography", "Electron microscopy (EM / cryo-EM)",
           "NMR", "Multiple methods", "Other methods", "Unidentified")


def base_sql(side):
    return f'TRIM(CAST("res_ID_res{side}" AS VARCHAR))'


def lw_sql():
    # The 12 conventional families combine WH/HW, WS/SW, HS/SH.
    # Do not reverse nucleotide order or reinterpret unidentified DSSR values.
    value = 'LOWER(TRIM(CAST("LW" AS VARCHAR)))'
    cases = []
    for family in FAMILIES[:-1]:
        first, second = family[1:]
        variants = sorted({family.lower(), (family[0] + second + first).lower()})
        literals = ", ".join(f"'{v}'" for v in variants)
        cases.append(f"WHEN {value} IN ({literals}) THEN '{family}'")
    return "CASE " + " ".join(cases) + " ELSE 'Unidentified' END"


def cell_predicate(pair, family):
    """The same base identity and geometry rules used by the aggregate query."""
    if pair not in PAIRS or family not in FAMILIES:
        raise ValueError("Invalid heatmap cell")
    a, b = pair.split("-")
    return f"({base_sql(1)} = ? AND {base_sql(2)} = ? AND {lw_sql()} = ?)", [a, b, family]



def selected_cell(event):
    """Decode the Vega-Lite point selection, validating both axis values."""
    selected = event.get("selection", {}).get("heatmap_cell", {})
    if isinstance(selected, list):
        selected = selected[0] if len(selected) == 1 else {}
    if not isinstance(selected, dict):
        return None
    pair, family = selected.get("pair"), selected.get("family")
    # Vega field selections can expose one-element arrays instead of scalars.
    if isinstance(pair, list):
        pair = pair[0] if len(pair) == 1 else None
    if isinstance(family, list):
        family = family[0] if len(family) == 1 else None
    if pair in PAIRS and family in FAMILIES:
        return pair, family
    return None


def heatmap_counts(db, bp_file):
    rows = db.execute(f"""
        SELECT {base_sql(1)} AS base1, {base_sql(2)} AS base2,
               {lw_sql()} AS family, COUNT(*) AS observations
        FROM read_parquet(?)
        WHERE {base_sql(1)} IN ('A','C','G','U')
          AND {base_sql(2)} IN ('A','C','G','U')
        GROUP BY 1, 2, 3
    """, [bp_file]).fetchall()
    counts = {(f"{a}-{b}", family): int(n) for a, b, family, n in rows}
    return pd.DataFrame([
        {"pair": pair, "family": family,
         "observations": counts.get((pair, family), 0)}
        for family in FAMILIES for pair in PAIRS
    ])


def method_counts(db, bp_file, meta_file):
    # Count only structures represented in the base-pair database, not chains
    # or metadata-only structures. Unknown chain metadata cannot override a
    # known method. Different known method categories count as Multiple.
    rows = db.execute("""
        WITH ids AS (
            SELECT DISTINCT PDB_ID FROM read_parquet(?) WHERE PDB_ID IS NOT NULL
        ), raw_methods AS (
            SELECT UPPER(TRIM(CAST(resolved_pdb_id AS VARCHAR))) AS pdb,
                   UPPER(TRIM(CAST(experimental_method AS VARCHAR))) AS method
            FROM read_parquet(?)
        ), flags AS (
            SELECT pdb, method,
                   regexp_matches(method, 'X[- ]?RAY') AS xray,
                   regexp_matches(method, 'ELECTRON MICROSCOPY|CRYO[- ]?EM') AS em,
                   regexp_matches(method, 'NMR') AS nmr
            FROM raw_methods
        ), categories AS (
            SELECT pdb, CASE
                WHEN method IS NULL OR method IN ('', '.', '?', '-', 'NA', 'N/A',
                    'NONE', 'NULL', 'NAN', 'UNKNOWN', 'UNIDENTIFIED', 'NOT AVAILABLE') THEN NULL
                WHEN CAST(xray AS INTEGER) + CAST(em AS INTEGER) + CAST(nmr AS INTEGER) > 1
                    THEN 'Multiple methods'
                WHEN xray THEN 'X-ray crystallography'
                WHEN em THEN 'Electron microscopy (EM / cryo-EM)'
                WHEN nmr THEN 'NMR'
                ELSE 'Other methods'
            END AS category
            FROM flags
        ), by_pdb AS (
            SELECT pdb, CASE
                WHEN COUNT(DISTINCT category) > 1 THEN 'Multiple methods'
                ELSE MAX(category)
            END AS category
            FROM categories GROUP BY pdb
        )
        SELECT COALESCE(category, 'Unidentified'), COUNT(*)
        FROM ids LEFT JOIN by_pdb
          ON UPPER(TRIM(CAST(ids.PDB_ID AS VARCHAR))) = by_pdb.pdb
        GROUP BY 1
    """, [bp_file, meta_file]).fetchall()
    counts = dict(rows)
    return pd.DataFrame([{"method": method, "structures": int(counts.get(method, 0))}
                         for method in METHODS])


def load_overview(bp_file, meta_file):
    # Independent connection and column-pruned aggregations; never load the
    # multi-million-row Parquet dataset into pandas.
    with duckdb.connect() as db:
        methods = method_counts(db, bp_file, meta_file)
        heatmap = heatmap_counts(db, bp_file)
    return methods, heatmap


def heatmap_table(data):
    """The exact same ordered 13-by-16 matrix, including zero cells."""
    table = data.pivot(index="family", columns="pair", values="observations")
    table = table.reindex(index=FAMILIES, columns=PAIRS).fillna(0).astype("int64")
    table.index.name = "Leontis–Westhof family"
    table.columns.name = None
    return table


def count_label_color(value, maximum, colors):
    """Choose readable text against the palette's RGB-interpolated cell color."""
    pos = log1p(max(0, value)) / log1p(max(1, maximum)) * (len(colors) - 1)
    i = min(int(pos), len(colors) - 2)
    frac = max(0, min(1, pos - i))
    rgb = [((1-frac)*int(colors[i][j:j+2], 16)
            + frac*int(colors[i+1][j:j+2], 16))/255 for j in (1, 3, 5)]
    linear = [v/12.92 if v <= 0.04045 else ((v+0.055)/1.055)**2.4 for v in rgb]
    luminance = sum(v*w for v, w in zip(linear, (0.2126, 0.7152, 0.0722)))
    return "#000000" if luminance >= 0.179 else "#FFFFFF"


def method_chart(data, label_color="#F1F5F9"):
    max_count = max(int(data.structures.max()), 1)
    chart = alt.Chart(data).encode(
        y=alt.Y("method:N", sort=list(METHODS), title=None,
                axis=alt.Axis(labelLimit=420, labelOverlap=False, labelFontSize=18,
                              labelLineHeight=20,
                              labelExpr="datum.label === 'Electron microscopy (EM / cryo-EM)' ? ['Electron microscopy', '(EM / cryo-EM)'] : datum.label")),
        x=alt.X("structures:Q", title="Unique PDB structures",
                scale=alt.Scale(domain=[0, max_count * 1.27]),
                axis=alt.Axis(format=",d", tickCount=5, labelFontSize=17, titleFontSize=19)),
        tooltip=[alt.Tooltip("method:N", title="Experimental method"),
                 alt.Tooltip("structures:Q", title="Unique structures", format=",d")],
    )
    return (chart.mark_bar(color="#2DD4BF", cornerRadiusEnd=4, size=23)
            + chart.mark_text(align="left", dx=7, fontSize=18, color=label_color)
            .encode(text=alt.Text("structures:Q", format=",d"))).properties(height=340)


def heatmap_chart(data, show_counts=False, palette=DEFAULT_PALETTE):
    colors = PALETTES[palette]
    maximum = max(int(data.observations.max()), 1)
    if show_counts:
        data = data.assign(label_color=[
            count_label_color(int(n), maximum, colors) for n in data.observations
        ])
    selection = alt.selection_point(name="heatmap_cell", fields=["pair", "family"],
                                    on="click", toggle=False, empty=False)
    ticks = [0] + [10**i for i in range(len(str(maximum))) if 10**i <= maximum]
    rect = (alt.Chart(data)
            .mark_rect(stroke="#101923", strokeWidth=0.8, cornerRadius=2, cursor="pointer")
            .encode(
                x=alt.X("pair:N", sort=list(PAIRS), title="Ordered nucleotide combination",
                        axis=alt.Axis(labelAngle=0, labelOverlap=False, labelFontSize=17, titleFontSize=19)),
                y=alt.Y("family:N", sort=list(FAMILIES), title="Leontis–Westhof family",
                        axis=alt.Axis(labelFontSize=18, labelOverlap=False, titleFontSize=19, labelLimit=240)),
                color=alt.Color("observations:Q", title="Observations",
                                scale=alt.Scale(type="symlog", constant=1, domain=[0, maximum],
                                                range=list(colors), interpolate="rgb"),
                                legend=alt.Legend(values=ticks, orient="bottom",
                                                  gradientLength=580, labelOverlap=False, labelFontSize=16, titleFontSize=18,
                                                  titleLimit=1000,
                                                  labelExpr="datum.value >= 1000000 ? format(datum.value/1000000, '.0f') + 'M' : datum.value >= 1000 ? format(datum.value/1000, '.0f') + 'k' : format(datum.value, '.0f')",
                                                  title="Observations (log-like scale)")),
                tooltip=[alt.Tooltip("pair:N", title="Ordered base pair"),
                         alt.Tooltip("family:N", title="LW family"),
                         alt.Tooltip("observations:Q", title="Observations", format=",d")],
            ))
    # A single point-selection parameter controls both number display modes.
    # The SVG labels are pointer-transparent in app.py so clicks on the text
    # reach the same underlying rect as clicks on its colored background.
    if not show_counts:
        return rect.add_params(selection).properties(height=560)
    numbers = (alt.Chart(data)
               .mark_text(fontWeight="bold", aria=False,
                          fontSize=alt.ExprRef(expr="datum.observations >= 1000000 ? 11 : datum.observations >= 100000 ? 12 : datum.observations >= 10000 ? 13 : 16"))
               .encode(x=alt.X("pair:N", sort=list(PAIRS)),
                       y=alt.Y("family:N", sort=list(FAMILIES)),
                       text=alt.Text("observations:Q", format=",d"),
                       color=alt.Color("label_color:N", scale=None, legend=None)))
    return (rect + numbers).resolve_scale(color="independent").add_params(selection).properties(height=560)


def heatmap_png(data, show_counts=False, palette=DEFAULT_PALETTE):
    """Generate a standalone, high-resolution PNG of the current heatmap."""
    import vl_convert as vlc
    chart = (heatmap_chart(data, show_counts, palette)
             .properties(width=1024, height=560)
             .configure(background="#101923", font="sans-serif")
             .configure_axis(labelColor="#F1F5F9", titleColor="#F1F5F9",
                             domainColor="#64748b", tickColor="#64748b")
             .configure_legend(labelColor="#F1F5F9", titleColor="#F1F5F9")
             .configure_view(stroke=None))
    return vlc.vegalite_to_png(chart.to_dict(), scale=2)
