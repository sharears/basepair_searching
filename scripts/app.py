import streamlit as st
import pandas as pd
import gdown
import duckdb
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d
from pathlib import Path
import os
import re
import json
import numpy as np
from collections import defaultdict
import pyarrow.parquet as pq
from PIL import Image
import base64
import py3Dmol
from groq import Groq

# ==================================================
# LLM CONFIG
# ==================================================
MODEL_NAME = "openai/gpt-oss-20b"


def get_groq_client():
    """
    Create Groq client using Streamlit secrets first, then environment variable.
    """

    if "GROQ_API_KEY" in st.secrets:
        api_key = st.secrets["GROQ_API_KEY"]
    else:
        api_key = os.environ.get("GROQ_API_KEY")

    if not api_key:
        return None

    return Groq(api_key=api_key)


# ==================================================
# Global CSS (labels + selectbox text)
# ==================================================
st.markdown(
    """
    <style>
    [data-testid="stWidgetLabel"] * {
        font-size: 24px !important;
        font-family: Arial, sans-serif !important;
        font-weight: 600 !important;
    }

    div[role="combobox"] {
        font-size: 22px !important;
        font-family: Arial, sans-serif !important;
    }

    div[role="listbox"] * {
        font-size: 22px !important;
        font-family: Arial, sans-serif !important;
        line-height: 1.4 !important;
    }
    </style>
    """,
    unsafe_allow_html=True
)


# ==================================================
# Allowed atoms dictionary
# ==================================================
ALLOWED_ATOMS = {
    "A": ["N1", "N3", "N6", "N7", "C2", "C8", "O2'"],
    "G": ["N1", "N2", "N3", "O6", "N7", "C8", "O2'"],
    "C": ["N3", "N4", "O2", "C5", "C6", "O2'"],
    "U": ["N3", "O2", "O4", "C5", "C6", "O2'"],
}


# ==================================================
# LLM parsing helpers
# ==================================================
def normalize_base_pair(bp):
    """
    Normalize base pair string to canonical format like G-C
    """
    bp = bp.strip().upper().replace("/", "-")
    parts = bp.split("-")
    if len(parts) != 2:
        return bp
    return f"{parts[0]}-{parts[1]}"


def parse_hbond_description_with_llm(bp, user_text):
    """Parse hydrogen bonds and supported biological/structural constraints."""
    client = get_groq_client()
    if client is None:
        st.session_state.search_error = "Groq API key unavailable."
        return None
    prompt = f"""Translate the RNA base-pair search into JSON only.
Selected base pair: {bp}. Allowed atoms: {ALLOWED_ATOMS}.
Return an object with keys:
hbonds (list of atom pairs such as G.O6-U.N3),
chain_relation (null/same/different),
rna_type (null/string), rna_scope (either/both),
organism (null/string), organism_scope (either/both),
experimental_method (null/string), exclude_method (null/string),
resolution_min (null/number), resolution_max (null/number),
residue1_index (null/integer), residue2_index (null/integer),
unsupported (list of constraints you cannot express).
Use null for unspecified fields; do not invent constraints.
For standard Watson-Crick G-C: G.O6-C.N4, G.N1-C.N3, G.N2-C.O2.
For standard Watson-Crick A-U: A.N1-U.N3, A.N6-U.O4.
At least one RNA chain means either, both means both.
Never silently omit unsupported user conditions.
Request: {user_text}"""
    try:
        response = client.chat.completions.create(
            model=MODEL_NAME, temperature=0,
            messages=[{"role": "system", "content": "Return only valid JSON."},
                      {"role": "user", "content": prompt}])
        raw = response.choices[0].message.content.strip()
        raw = re.sub(r"^\x60{3}(?:json)?\\s*|\\s*\x60{3}$", "", raw).strip()
        parsed = json.loads(raw)
        if not isinstance(parsed, dict):
            raise ValueError("Expected JSON object")
        return parsed
    except Exception as exc:
        st.session_state.search_error = f"LLM interpretation failed: {exc}"
        return None


def validate_search(parsed, bp):
    allowed = {"hbonds", "chain_relation", "rna_type", "rna_scope",
               "organism", "organism_scope", "experimental_method",
               "exclude_method", "resolution_min", "resolution_max",
               "residue1_index", "residue2_index", "unsupported"}
    if set(parsed) - allowed:
        raise ValueError("The interpretation contains unknown conditions.")
    if parsed.get("unsupported"):
        raise ValueError("Unsupported conditions: " + ", ".join(map(str, parsed["unsupported"])))
    raw = parsed.get("hbonds")
    if not isinstance(raw, list) or not raw:
        raise ValueError("Please specify a recognizable hydrogen-bond pattern.")
    bonds = validate_hbonds(raw, bp)
    if len(bonds) != len(raw):
        raise ValueError("An interpreted hydrogen bond is invalid.")
    criteria = {k: parsed.get(k) for k in allowed - {"hbonds", "unsupported"}}
    if criteria["chain_relation"] not in (None, "same", "different"):
        raise ValueError("Invalid chain relationship.")
    for name in ("rna_scope", "organism_scope"):
        if criteria[name] not in (None, "either", "both"):
            raise ValueError(f"Invalid {name}.")
    for name in ("resolution_min", "resolution_max"):
        v = criteria[name]
        if v is not None and (isinstance(v, bool) or not isinstance(v, (int, float))
                              or not np.isfinite(v) or v <= 0):
            raise ValueError(f"Invalid {name}.")
    lo, hi = criteria["resolution_min"], criteria["resolution_max"]
    if lo is not None and hi is not None and lo > hi:
        raise ValueError("Minimum resolution exceeds maximum.")
    for name in ("residue1_index", "residue2_index"):
        v = criteria[name]
        if v is not None and (isinstance(v, bool) or not isinstance(v, int)):
            raise ValueError(f"Invalid {name}.")
    if "NMR" in str(criteria["experimental_method"] or "").upper() and (lo is not None or hi is not None):
        raise ValueError("NMR structures cannot use this resolution cutoff.")
    return bonds, criteria


def search_summary(bp, bonds, criteria):
    parts = [f"Base pair: {bp}", "Hydrogen bonds: " + ", ".join(bonds)]
    if criteria.get("chain_relation"):
        parts.append("Chains: " + criteria["chain_relation"])
    for field, label in (("rna_type", "RNA"), ("organism", "Organism"),
                         ("experimental_method", "Method"), ("exclude_method", "Exclude method")):
        if criteria.get(field):
            parts.append(f"{label}: {criteria[field]}")
    for field in ("resolution_min", "resolution_max", "residue1_index", "residue2_index"):
        if criteria.get(field) is not None:
            parts.append(f"{field}: {criteria[field]}")
    return " | ".join(parts)


def validate_hbonds(hbonds, bp):
    """
    Validate and clean LLM-generated or manually entered hydrogen bonds.
    Expected format: G.O6-C.N4
    """
    bp = normalize_base_pair(bp)
    bp_parts = bp.split("-")
    if len(bp_parts) != 2:
        return []

    allowed_residues = set(bp_parts)
    pattern = re.compile(r"^[ACGU]\.[A-Za-z0-9']+-[ACGU]\.[A-Za-z0-9']+$")

    cleaned = []

    for h in hbonds:
        h = h.strip()
        if not pattern.match(h):
            continue

        left, right = h.split("-")
        res1, atom1 = left.split(".", 1)
        res2, atom2 = right.split(".", 1)

        if res1 not in allowed_residues or res2 not in allowed_residues:
            continue

        if atom1 not in ALLOWED_ATOMS.get(res1, []):
            continue

        if atom2 not in ALLOWED_ATOMS.get(res2, []):
            continue

        cleaned.append(h)

    # Remove duplicates while preserving order
    seen = set()
    unique_cleaned = []
    for h in cleaned:
        if h not in seen:
            unique_cleaned.append(h)
            seen.add(h)

    return unique_cleaned


def parse_manual_hbonds(bp, manual_text):
    """
    Parse comma-separated manual input:
    G.O6-C.N4, G.N1-C.N3, G.N2-C.O2
    """
    raw = [x.strip() for x in manual_text.split(",") if x.strip()]
    return validate_hbonds(raw, bp)


# ==================================================
# Parquet datasets and DuckDB search
# ==================================================
BP_FILE = "bp_data.parquet"
META_FILE = "pdb_info.parquet"
BP_ID = "1wFfWrJjfSTYxSImN-Pzy_NnmFpAHKMwS"
META_ID = "1_qteXhBBB4Mcs3bbAt-QBNyCFXgHavoX"

@st.cache_resource
def database():
    return duckdb.connect(database=":memory:")

# Column-aware filters. Metadata fields are joined before filtering.
FILTER_COLUMNS = {
    "PDB ID": ("PDB_ID", "category"),
    "Molecule / RNA identity (residue 1)": ("rna_identity_res1", "category"),
    "Molecule / RNA identity (residue 2)": ("rna_identity_res2", "category"),
    "RNA class (residue 1)": ("rna_class_res1", "category"),
    "RNA class (residue 2)": ("rna_class_res2", "category"),
    "Organism (residue 1)": ("organism_res1", "category"),
    "Organism (residue 2)": ("organism_res2", "category"),
    "Experimental method": ("experimental_method", "category"),
    "Resolution (Å)": ("resolution", "number"),
}
META_SQL = f"""
    SELECT resolved_pdb_id, chain_id,
        MAX(organism_cleaned) AS organism,
        MAX(rna_identity) AS rna_identity,
        MAX(rna_class) AS rna_class,
        MAX(experimental_method) AS experimental_method,
        MAX(TRY_CAST(resolution AS DOUBLE)) AS resolution
    FROM read_parquet('{META_FILE}')
    GROUP BY resolved_pdb_id, chain_id
"""

def filtered_relation(bp, hbonds, active_filters=()):
    """Return parameterized SQL and arguments for ALL matching observations."""
    params = [bp, "-".join(bp.split("-")[::-1])]
    terms = ["base_pair IN (?, ?)"]
    for bond in hbonds:
        reverse = "-".join(bond.split("-")[::-1])
        terms.append("(" + " OR ".join(
            f"atoms_ID_hbond_{i} IN (?, ?)" for i in range(1, 8)
        ) + ")")
        params.extend([v for _ in range(7) for v in (bond, reverse)])
    base_where = " AND ".join(terms)
    bond_columns = []
    for j, bond in enumerate(hbonds):
        reverse = "-".join(bond.split("-")[::-1])
        alternatives = ", ".join(
            f"CASE WHEN atoms_ID_hbond_{i} IN ('{bond}', '{reverse}') "
            f"THEN TRY_CAST(distance_hbond_{i} AS DOUBLE) END"
            for i in range(1, 8)
        )
        bond_columns.append(f"COALESCE({alternatives}) AS bond_distance_{j + 1}")
    select_meta = """
        m1.organism AS organism_res1, m1.rna_identity AS rna_identity_res1,
        m1.rna_class AS rna_class_res1,
        m2.organism AS organism_res2, m2.rna_identity AS rna_identity_res2,
        m2.rna_class AS rna_class_res2,
        COALESCE(m1.experimental_method, m2.experimental_method) AS experimental_method,
        COALESCE(m1.resolution, m2.resolution) AS resolution
    """
    clauses = []
    for filt in active_filters:
        column, kind = filt["column"], filt["kind"]
        if kind == "category":
            values = list(filt.get("values", ()))
            if not values:
                continue
            placeholders = ", ".join("?" for _ in values)
            operator = "NOT IN" if filt.get("mode") == "Exclude" else "IN"
            clauses.append(f'"{column}" {operator} ({placeholders})')
            params.extend(values)
        elif kind == "number":
            numeric = f'TRY_CAST("{column}" AS DOUBLE)'
            if filt.get("min") is not None:
                clauses.append(f"{numeric} >= ?")
                params.append(float(filt["min"]))
            if filt.get("max") is not None:
                clauses.append(f"{numeric} <= ?")
                params.append(float(filt["max"]))
    criteria = st.session_state.get("query_criteria") or {}
    if criteria.get("chain_relation"):
        op = "<>" if criteria["chain_relation"] == "different" else "="
        clauses.append(f"chain_ID_res1 {op} chain_ID_res2")
    for i in (1, 2):
        v = criteria.get(f"residue{i}_index")
        if v is not None:
            clauses.append(f"TRY_CAST(res_index_res{i} AS INTEGER) = ?")
            params.append(v)
    for field, cols in (("rna_type", ("rna_identity_res1", "rna_identity_res2")),
                        ("organism", ("organism_res1", "organism_res2"))):
        v = criteria.get(field)
        if v:
            scope = criteria.get("rna_scope" if field == "rna_type" else "organism_scope")
            joiner = " AND " if scope == "both" else " OR "
            if field == "rna_type":
                exprs = [f"(COALESCE({col}, '') ILIKE ? OR COALESCE(rna_class_res{i}, '') ILIKE ?)"
                         for i, col in enumerate(cols, 1)]
                params.extend([f"%{v}%"] * 4)
            else:
                exprs = [f"COALESCE({col}, '') ILIKE ?" for col in cols]
                params.extend([f"%{v}%"] * 2)
            clauses.append("(" + joiner.join(exprs) + ")")
    if criteria.get("experimental_method"):
        clauses.append("COALESCE(experimental_method, '') ILIKE ?")
        params.append(f"%{criteria['experimental_method']}%")
    if criteria.get("exclude_method"):
        clauses.append("COALESCE(experimental_method, '') NOT ILIKE ?")
        params.append(f"%{criteria['exclude_method']}%")
    for field, op in (("resolution_min", ">="), ("resolution_max", "<=")):
        if criteria.get(field) is not None:
            clauses.append(f"resolution {op} ?")
            params.append(criteria[field])
    sql = f"""
        WITH matched AS (
            SELECT * FROM read_parquet('{BP_FILE}') WHERE {base_where}
        ), enriched AS (
            SELECT matched.*, {select_meta}, {", ".join(bond_columns)}
            FROM matched
            LEFT JOIN ({META_SQL}) m1
                ON matched.PDB_ID=m1.resolved_pdb_id AND matched.chain_ID_res1=m1.chain_id
            LEFT JOIN ({META_SQL}) m2
                ON matched.PDB_ID=m2.resolved_pdb_id AND matched.chain_ID_res2=m2.chain_id
        )
        SELECT * FROM enriched
        {('WHERE ' + ' AND '.join(clauses)) if clauses else ''}
    """
    return sql, params


def search_pairs(bp, hbonds, active_filters=()):
    sql, params = filtered_relation(bp, hbonds, active_filters)
    db = database()
    total = db.execute(f"SELECT COUNT(*) FROM ({sql}) filtered", params).fetchone()[0]
    if not total:
        return pd.DataFrame(), 0
    result = db.execute(f"SELECT * FROM ({sql}) filtered LIMIT 1000", params).df()
    for bond in hbonds:
        reverse = "-".join(bond.split("-")[::-1])
        result[bond] = result.apply(
            lambda row: next(
                (row[f"distance_hbond_{i}"] for i in range(1, 8)
                 if row[f"atoms_ID_hbond_{i}"] in (bond, reverse)), None
            ), axis=1
        )
    return result, total


@st.cache_data(show_spinner=False, max_entries=16)
def filter_options(bp, bonds, prior_filters, column, query, criteria_signature=""):
    """Search distinct values in all matches, returning at most 100 suggestions."""
    sql, params = filtered_relation(bp, bonds, prior_filters)
    pattern = f"%{query.strip()}%"
    rows = database().execute(
        f'SELECT DISTINCT CAST("{column}" AS VARCHAR) AS v '
        f'FROM ({sql}) filtered '
        f'WHERE "{column}" IS NOT NULL AND CAST("{column}" AS VARCHAR) ILIKE ? '
        f'ORDER BY v LIMIT 100', params + [pattern]
    ).fetchall()
    return [row[0] for row in rows]


@st.cache_data(show_spinner=False, max_entries=12)
def distance_distributions(bp, bonds, active_filters=(), criteria_signature=""):
    """Bin bond distances across ALL filtered observations in DuckDB."""
    sql, params = filtered_relation(bp, bonds, active_filters)
    output = {}
    for bond in bonds:
        reverse = "-".join(bond.split("-")[::-1])
        choices = "COALESCE(" + ", ".join(
            f"CASE WHEN atoms_ID_hbond_{i} IN (?, ?) "
            f"THEN TRY_CAST(distance_hbond_{i} AS DOUBLE) END"
            for i in range(1, 8)
        ) + ")"
        args = [v for _ in range(7) for v in (bond, reverse)] + params
        query = f"""
            WITH distances AS (
                SELECT {choices} AS distance FROM ({sql}) filtered
            )
            SELECT CAST(ROUND(distance / 0.02) AS INTEGER) AS bin,
                   COUNT(*) AS n
            FROM distances
            WHERE distance IS NOT NULL AND isfinite(distance) AND distance > 0
            GROUP BY 1 ORDER BY 1
        """
        output[bond] = database().execute(query, args).fetchall()
    return output


def show_distance_kde(bp, bonds, active_filters=()):
    signature = json.dumps(st.session_state.get("query_criteria") or {}, sort_keys=True)
    distributions = distance_distributions(bp, tuple(bonds), tuple(active_filters), signature)
    valid = [(bond, bins) for bond, bins in distributions.items()
             if sum(count for _, count in bins) >= 3 and len(bins) >= 2]
    st.subheader("Hydrogen-bond distance distributions")
    if not valid:
        st.info("Not enough varying hydrogen-bond distances to estimate a KDE.")
        return
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for bond, bins in valid:
        positions = np.array([b * 0.02 for b, _ in bins], dtype=float)
        weights = np.array([n for _, n in bins], dtype=float)
        n = int(weights.sum())
        mean = np.average(positions, weights=weights)
        std = np.sqrt(np.average((positions - mean) ** 2, weights=weights))
        if std <= 0:
            continue
        # Scott's rule; smooth weighted histogram to approximate Gaussian KDE.
        bandwidth = max(std * n ** (-1 / 5), 0.02)
        x = np.arange(positions.min() - 4 * bandwidth,
                      positions.max() + 4 * bandwidth + 0.02, 0.02)
        hist = np.zeros(len(x))
        indices = np.rint((positions - x[0]) / 0.02).astype(int)
        np.add.at(hist, indices, weights)
        density = gaussian_filter1d(hist, bandwidth / 0.02) / (n * 0.02)
        ax.plot(x, density, linewidth=2, label=f"{bond} (n={n:,})")
    ax.set_xlabel("Hydrogen-bond distance (Å)")
    ax.set_ylabel("Probability density")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.2)
    fig.tight_layout()
    st.pyplot(fig)
    plt.close(fig)
    st.caption("Each curve is normalized separately. KDE uses all matching observations, "
               "not just the 1,000 displayed rows; distances are binned at 0.02 Å.")


# ==================================================
# 3D structure rendering helper
# ==================================================
def render_basepair_3d(
    pdb_id,
    chain1, resi1, icode1,
    chain2, resi2, icode2,
    base1=None, base2=None
):
    view = py3Dmol.view(query=f"pdb:{str(pdb_id).lower()}", width=700, height=520)
    view.setBackgroundColor("white")

    base_colors = {"A": "orange", "G": "green", "C": "cyan", "U": "brown"}

    def norm_chain(x):
        return str(x).strip()

    def norm_resi(x):
        return int(float(x))

    def norm_icode(x):
        if x is None or (isinstance(x, float) and pd.isna(x)):
            return None
        s = str(x).strip()
        if not s or s.lower() == "nan":
            return None
        return s

    def make_sel(chain, resi, icode):
        sel = {"chain": norm_chain(chain), "resi": norm_resi(resi)}
        ic = norm_icode(icode)
        if ic:
            sel["icode"] = ic
        return sel

    sel1 = make_sel(chain1, resi1, icode1)
    sel2 = make_sel(chain2, resi2, icode2)

    view.setStyle({}, {"stick": {"radius": 0.12, "color": "lightgray"}})
    view.zoomTo()

    view.setStyle(
        sel1,
        {"stick": {"radius": 0.30, "color": base_colors.get(str(base1).strip(), "orange")}}
    )
    view.setStyle(
        sel2,
        {"stick": {"radius": 0.30, "color": base_colors.get(str(base2).strip(), "green")}}
    )

    view.zoomTo({"or": [sel1, sel2]})

    label1 = f"{norm_chain(chain1)}:{norm_resi(resi1)}{norm_icode(icode1) or ''}"
    label2 = f"{norm_chain(chain2)}:{norm_resi(resi2)}{norm_icode(icode2) or ''}"

    view.addLabel(
        f"{str(pdb_id).upper()}  {label1} – {label2}",
        {
            "fontColor": "black",
            "backgroundColor": "white",
            "borderColor": "gray",
            "borderThickness": 1
        }
    )

    st.components.v1.html(view._make_html(), height=540)


# ==================================================
# STEP 1 — Page setup
# ==================================================
def svg_to_base64(svg_path):
    with open(svg_path, "rb") as f:
        return base64.b64encode(f.read()).decode("utf-8")


st.set_page_config(layout="wide")

svg_b64 = svg_to_base64("assets/weird_bps.svg")

st.markdown(
    f"""
    <div style="display:flex; justify-content:center;">
        <img src="data:image/svg+xml;base64,{svg_b64}"
             style="width:70vw; max-width:1400px;">
    </div>
    """,
    unsafe_allow_html=True
)

st.markdown(
    """
    <div style="
        font-family: Arial, sans-serif;
        font-size: 36px;
        color: orange;
        text-align: center;
        margin-top: 12px;
    ">
        RNA Base Pair Explorer
    </div>
    """,
    unsafe_allow_html=True
)


# ==================================================
# Google Drive data loading
# ==================================================
if "data_loaded" not in st.session_state:
    st.session_state.data_loaded = False
if "results" not in st.session_state:
    st.session_state.results = None
if "result_count" not in st.session_state:
    st.session_state.result_count = 0
if "parsed_hbonds" not in st.session_state:
    st.session_state.parsed_hbonds = []
if "query_criteria" not in st.session_state:
    st.session_state.query_criteria = {}
if "search_summary" not in st.session_state:
    st.session_state.search_summary = ""
if "search_bp" not in st.session_state:
    st.session_state.search_bp = None
if "filter_rows" not in st.session_state:
    st.session_state.filter_rows = []
if "filter_serial" not in st.session_state:
    st.session_state.filter_serial = 0
if "search_error" not in st.session_state:
    st.session_state.search_error = None

def ensure_download(file_id, path):
    if Path(path).is_file() and Path(path).stat().st_size > 0:
        return
    temp = path + ".partial"
    try:
        gdown.download(id=file_id, output=temp, quiet=True)
        if not Path(temp).exists():
            raise RuntimeError(f"Google Drive download failed: {path}")
        duckdb.connect().execute("SELECT * FROM read_parquet(?) LIMIT 1", [temp])
        Path(temp).replace(path)
    finally:
        Path(temp).unlink(missing_ok=True)

if st.button("Load database"):
    try:
        with st.spinner("Downloading/opening databases..."):
            ensure_download(BP_ID, BP_FILE)
            ensure_download(META_ID, META_FILE)
            st.session_state.data_loaded = True
    except Exception as exc:
        st.error(f"Database download error: {exc}")

if not st.session_state.data_loaded:
    st.info("Click **Load database** to start.")
    st.stop()


# ==================================================
# STEP 5 — Safe zone
# ==================================================
db = database()
try:
    bp_count, pdb_count = db.execute(
        f"SELECT COUNT(*), COUNT(DISTINCT PDB_ID) FROM read_parquet('{BP_FILE}')"
    ).fetchone()
    bp_options = [r[0] for r in db.execute(
        f"SELECT DISTINCT base_pair FROM read_parquet('{BP_FILE}') ORDER BY base_pair"
    ).fetchall()]
except Exception as exc:
    st.error(f"Unable to query database: {exc}")
    st.stop()

st.markdown(
    f"""
    <div style="
        background-color: #e6f4ea;
        border-left: 6px solid #2e7d32;
        padding: 14px 18px;
        border-radius: 6px;
        font-family: Arial, sans-serif;
        font-size: 22px;
        color: #1b5e20;
        margin-top: 10px;
        margin-bottom: 10px;
    ">
        <b>Database loaded:</b> {pdb_count:,} unique structures
        ({bp_count:,} base pairs)
    </div>
    """,
    unsafe_allow_html=True
)

st.markdown(
    """
    <style>
    span[data-testid="stWidgetLabel"] {
        font-size: 30px !important;
        font-family: Arial, sans-serif !important;
        font-weight: 600;
    }
    </style>
    """,
    unsafe_allow_html=True
)


# ==================================================
# User inputs
# ==================================================
st.markdown(
    """
    <div style="
        font-family: Arial, sans-serif;
        font-size: 30px;
        font-weight: 700;
        color: white;
        margin-bottom: 12px;
    ">
        Search criteria
    </div>
    """,
    unsafe_allow_html=True
)

col1, col2 = st.columns([1, 2])

with col1:
    bp = st.selectbox(
        "Select base pair",
        bp_options,
        key="bp_select"
    )

with col2:
    input_mode = st.radio(
        "Hydrogen-bond input mode",
        ["Natural language", "Manual list"],
        horizontal=True,
        key="input_mode"
    )

    if input_mode == "Natural language":
        hbond_description = st.text_area(
            "Describe hydrogen bonds and optional biological/structural conditions",
            placeholder=(
                "Example: standard Watson–Crick G-C hydrogen bonds, "
                "with G.O6 to C.N4, G.N1 to C.N3, and G.N2 to C.O2"
            ),
            key="hbond_description",
            height=120
        )
        manual_hbonds_input = ""
    else:
        manual_hbonds_input = st.text_input(
            "Hydrogen bonds (comma-separated)",
            placeholder="e.g. G.O6-C.N4, G.N1-C.N3, G.N2-C.O2",
            key="hbonds_input"
        )
        hbond_description = ""


# ==================================================
# Run search
# ==================================================
if st.button("Search"):
    st.session_state.search_error = None
    st.session_state.search_bp = bp
    st.session_state.query_criteria = {}
    st.session_state.search_summary = ""
    st.session_state.filter_rows = []
    st.session_state.filter_serial += 1
    st.session_state.last_filter_signature = ()
    st.session_state.parsed_hbonds = []
    st.session_state.results = None
    st.session_state.result_count = 0

    if input_mode == "Natural language":
        if not hbond_description.strip():
            st.session_state.search_error = "Please describe at least one hydrogen bond."
        else:
            with st.spinner("Interpreting search conditions..."):
                parsed = parse_hbond_description_with_llm(bp, hbond_description)
            if parsed is not None:
                try:
                    parsed_hbonds, criteria = validate_search(parsed, bp)
                    st.session_state.parsed_hbonds = parsed_hbonds
                    st.session_state.query_criteria = criteria
                    st.session_state.search_summary = search_summary(bp, parsed_hbonds, criteria)
                    with st.spinner("Searching complete database..."):
                        st.session_state.results, st.session_state.result_count = search_pairs(bp, parsed_hbonds)
                except Exception as exc:
                    st.session_state.search_error = str(exc)

    else:
        parsed_hbonds = parse_manual_hbonds(bp, manual_hbonds_input)

        if not parsed_hbonds:
            st.session_state.search_error = (
                "Please enter valid hydrogen bonds like G.O6-C.N4, G.N1-C.N3."
            )
        else:
            st.session_state.parsed_hbonds = parsed_hbonds
            st.session_state.search_summary = search_summary(bp, parsed_hbonds, {})
            with st.spinner("Searching base-pair database..."):
                st.session_state.results, st.session_state.result_count = search_pairs(bp, parsed_hbonds)


# ==================================================
# Display parse/search status
# ==================================================
if st.session_state.search_error:
    st.warning(st.session_state.search_error)

if st.session_state.search_summary:
    st.markdown("**Interpreted search:** " + st.session_state.search_summary)

if st.session_state.parsed_hbonds:
    st.markdown(
        f"**Interpreted hydrogen bonds:** {', '.join(st.session_state.parsed_hbonds)}"
    )


# ==================================================
# Optional, cumulative filters (applied to the complete DuckDB result set)
# ==================================================
if st.session_state.results is not None and st.session_state.parsed_hbonds:
    available_filter_columns = dict(FILTER_COLUMNS)
    for j, bond in enumerate(st.session_state.parsed_hbonds):
        available_filter_columns[f"Distance: {bond} (Å)"] = (f"bond_distance_{j + 1}", "number")
    with st.expander("Filter results", expanded=bool(st.session_state.filter_rows)):
        st.caption("Add filters to narrow all matching observations. "
                   "Categorical options are searchable; type to find values beyond the first 100.")
        for idx, item in enumerate(st.session_state.filter_rows):
            fid = item["id"]
            left, right = st.columns([5, 1])
            with left:
                label = st.selectbox(
                    f"Filter {idx + 1} — column",
                    list(available_filter_columns),
                    index=list(available_filter_columns).index(item["label"]) if item["label"] in available_filter_columns else 0,
                    key=f"filter_col_{fid}",
                )
            with right:
                remove = st.button("Remove", key=f"remove_filter_{fid}")
            if remove:
                st.session_state.filter_rows.pop(idx)
                st.rerun()
            item["label"] = label
            column, kind = available_filter_columns[label]
            item["column"], item["kind"] = column, kind
            if kind == "category":
                mode = st.radio("Keep or remove matching values",
                                ["Include", "Exclude"], horizontal=True,
                                key=f"filter_mode_{fid}")
                search_text = st.text_input(
                    "Search available values (leave blank for first 100)",
                    key=f"filter_search_{fid}")
                previous = tuple(
                    (f["column"], f["kind"], f.get("mode", "Include"),
                     tuple(f.get("values", ())), f.get("min"), f.get("max"))
                    for f in st.session_state.filter_rows[:idx]
                    if f.get("values") or f.get("min") is not None or f.get("max") is not None
                )
                previous_filters = tuple(
                    dict(column=c, kind=k, mode=m, values=v, min=lo, max=hi)
                    for c, k, m, v, lo, hi in previous
                )
                try:
                    suggestions = filter_options(
                        st.session_state.search_bp,
                        tuple(st.session_state.parsed_hbonds),
                        previous_filters, column, search_text,
                        json.dumps(st.session_state.get("query_criteria") or {}, sort_keys=True))
                except Exception as exc:
                    st.warning(f"Could not load values: {exc}")
                    suggestions = []
                selected = st.multiselect(
                    "Select one or more values",
                    options=list(dict.fromkeys(
                        list(item.get("values", ())) + suggestions)),
                    default=list(item.get("values", ())),
                    key=f"filter_values_{fid}",
                )
                item["values"] = selected
                item["mode"] = mode
            else:
                lo, hi = st.columns(2)
                with lo:
                    lower = st.number_input("Minimum (optional)", value=None,
                                            key=f"filter_min_{fid}")
                with hi:
                    upper = st.number_input("Maximum (optional)", value=None,
                                            key=f"filter_max_{fid}")
                item["min"], item["max"] = lower, upper
        if st.button("+ Add another filter"):
            st.session_state.filter_serial += 1
            st.session_state.filter_rows.append({
                "id": st.session_state.filter_serial,
                "label": "Molecule / RNA identity (residue 1)",
                "column": "rna_identity_res1", "kind": "category",
                "mode": "Include", "values": [],
            })
            st.rerun()
        if st.session_state.filter_rows and st.button("Clear all filters"):
            st.session_state.filter_rows = []
            st.rerun()

    active_filters = tuple(
        dict(column=f["column"], kind=f["kind"],
             mode=f.get("mode", "Include"),
             values=tuple(f.get("values", ())),
             min=f.get("min"), max=f.get("max"))
        for f in st.session_state.filter_rows
        if (f.get("values") if f["kind"] == "category"
            else f.get("min") is not None or f.get("max") is not None)
    )
    if active_filters:
        try:
            with st.spinner("Applying filters to all matching observations..."):
                st.session_state.results, st.session_state.result_count = search_pairs(
                    st.session_state.search_bp,
                    st.session_state.parsed_hbonds, active_filters)
        except Exception as exc:
            st.error(f"Could not apply filters: {exc}")
    else:
        # Restore unfiltered matches when filters are cleared.
        if st.session_state.get("last_filter_signature"):
            st.session_state.results, st.session_state.result_count = search_pairs(
                st.session_state.search_bp, st.session_state.parsed_hbonds)
    st.session_state.last_filter_signature = active_filters
else:
    active_filters = ()

# ==================================================
# Results
# ==================================================
results = st.session_state.results

if results is not None:
    st.markdown(f"### Results ({st.session_state.result_count:,} matches)")

    if results.empty:
        st.info("No matching base pairs found.")
    else:
        # Select a base-pair instance directly from the search results table.
        # PDB_ID is displayed first to make the row easy to select.
        display_columns = ["PDB_ID"] + [c for c in results.columns if c != "PDB_ID"]
        table_event = st.dataframe(
            results[display_columns].reset_index(drop=True),
            use_container_width=True,
            hide_index=True,
            on_select="rerun",
            selection_mode="single-row",
            key=f"bp_results_table_{st.session_state.filter_serial}_{hash(str(active_filters))}",
        )

        try:
            show_distance_kde(st.session_state.search_bp, st.session_state.parsed_hbonds, active_filters)
        except Exception as exc:
            st.warning(f"Distance distribution unavailable: {exc}")

        selected_rows = table_event.selection.rows
        if selected_rows:
            row = results.iloc[selected_rows[0]]
            st.subheader("Interactive 3D base-pair view")
            render_basepair_3d(
                pdb_id=row["PDB_ID"],
                chain1=row["chain_ID_res1"],
                resi1=row["res_index_res1"],
                icode1=row.get("icode_res1"),
                chain2=row["chain_ID_res2"],
                resi2=row["res_index_res2"],
                icode2=row.get("icode_res2"),
                base1=row["res_ID_res1"],
                base2=row["res_ID_res2"],
            )

        st.caption(f"Showing {len(results):,} of {st.session_state.result_count:,} matches; download includes displayed matches.")

        st.download_button(
            label="Download displayed results as CSV",
            data=results.to_csv(index=False),
            file_name="bp_search_results.csv",
            mime="text/csv"
        )