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
    """
    Convert user natural-language description into strict hydrogen-bond list.
    Returns a list like:
    ["G.O6-C.N4", "G.N1-C.N3", "G.N2-C.O2"]
    """
    client = Groq(api_key=st.secrets.get("GROQ_API_KEY"))
    if client is None:
        return []

    bp = normalize_base_pair(bp)

    prompt = f"""
You are an expert assistant for RNA base-pair hydrogen bond search.

Your task is to convert a user's natural-language description of hydrogen bonds
into a strict JSON object for database searching.

SELECTED BASE PAIR:
{bp}

ALLOWED RESIDUES:
Only use the two residues present in this selected base pair: {bp}

ALLOWED ATOMS:
A: {ALLOWED_ATOMS["A"]}
G: {ALLOWED_ATOMS["G"]}
C: {ALLOWED_ATOMS["C"]}
U: {ALLOWED_ATOMS["U"]}

OUTPUT FORMAT:
Return ONLY a valid JSON object in exactly this format:
{{
  "hbonds": ["G.O6-C.N4", "G.N1-C.N3", "G.N2-C.O2"]
}}

STRICT RULES:
1. Output JSON only
2. Do not write markdown
3. Do not explain anything
4. Do not include comments
5. Each hydrogen bond must use this exact format:
   Residue.Atom-Residue.Atom
6. Keep the residue letters explicitly included
7. Use only residues from the selected base pair: {bp}
8. Use only atoms from the allowed atom lists
9. If the user describes standard Watson-Crick GC pairing, return:
   {{"hbonds": ["G.O6-C.N4", "G.N1-C.N3", "G.N2-C.O2"]}}
10. If the user describes standard Watson-Crick AU pairing, return:
   {{"hbonds": ["A.N1-U.N3", "A.N6-U.O4"]}}
11. If the request is ambiguous, unclear, or impossible, return:
   {{"hbonds": []}}

EXAMPLES:

Example 1
Selected base pair: G-C
User: standard Watson-Crick GC hydrogen bonds
Output:
{{"hbonds": ["G.O6-C.N4", "G.N1-C.N3", "G.N2-C.O2"]}}

Example 2
Selected base pair: G-C
User: guanine O6 to cytosine N4, guanine N1 to cytosine N3, and guanine N2 to cytosine O2
Output:
{{"hbonds": ["G.O6-C.N4", "G.N1-C.N3", "G.N2-C.O2"]}}

Example 3
Selected base pair: A-U
User: Watson-Crick AU pair
Output:
{{"hbonds": ["A.N1-U.N3", "A.N6-U.O4"]}}

Example 4
Selected base pair: G-U
User: guanine O6 with uridine N3
Output:
{{"hbonds": ["G.O6-U.N3"]}}

USER REQUEST:
\"\"\"{user_text}\"\"\"
"""

    try:
        response = client.chat.completions.create(
            model=MODEL_NAME,
            temperature=0,
            messages=[
                {
                    "role": "system",
                    "content": (
                        "You are a precise RNA hydrogen-bond parser. "
                        "You must return only valid JSON. "
                        "Never include explanation, markdown, or extra text."
                        )
                },
                {
                    "role": "user",
                    "content": prompt
                }
            ]
        )

        content = response.choices[0].message.content.strip()
        #st.write("Raw model text:", content)  # Debugging line to show raw LLM output
        parsed = json.loads(content)
        hbonds = parsed.get("hbonds", [])

        #st.write("Parsed JSON hbonds:", hbonds)  # Debugging line to show parsed hbonds list
        if not isinstance(hbonds, list):
            return []

        return [str(x).strip() for x in hbonds if str(x).strip()]

    except Exception as e:
        # Keep service failures distinct from an uninterpretable description.
        st.session_state.search_error = (
            f"LLM service error: {e}. Please try again or use manual mode."
        )
        return None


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

def search_pairs(bp, hbonds):
    db = database()
    parts = bp.split("-")
    params = [bp, "-".join(parts[::-1])]
    filters = ["base_pair IN (?, ?)"]
    for bond in hbonds:
        rev = "-".join(bond.split("-")[::-1])
        terms = []
        for i in range(1, 8):
            terms.append(f"(atoms_ID_hbond_{i} IN (?, ?))")
            params.extend([bond, rev])
        filters.append("(" + " OR ".join(terms) + ")")
    where = " AND ".join(filters)
    total = db.execute(
        f"SELECT COUNT(*) FROM read_parquet('{BP_FILE}') WHERE {where}", params
    ).fetchone()[0]
    if not total:
        return pd.DataFrame(), 0
    query = f"""
    WITH hits AS (
        SELECT * FROM read_parquet('{BP_FILE}') WHERE {where} LIMIT 1000
    ), meta AS (
        SELECT resolved_pdb_id, chain_id,
            MAX(organism_cleaned) AS organism,
            MAX(rna_identity) AS rna_identity,
            MAX(rna_class) AS rna_class,
            MAX(experimental_method) AS experimental_method,
            MAX(TRY_CAST(resolution AS DOUBLE)) AS resolution
        FROM read_parquet('{META_FILE}')
        GROUP BY resolved_pdb_id, chain_id
    )
    SELECT hits.*,
        m1.organism AS organism_res1, m1.rna_identity AS rna_identity_res1,
        m1.rna_class AS rna_class_res1,
        m2.organism AS organism_res2, m2.rna_identity AS rna_identity_res2,
        m2.rna_class AS rna_class_res2,
        COALESCE(m1.experimental_method, m2.experimental_method) AS experimental_method,
        COALESCE(m1.resolution, m2.resolution) AS resolution
    FROM hits
    LEFT JOIN meta m1 ON hits.PDB_ID=m1.resolved_pdb_id AND hits.chain_ID_res1=m1.chain_id
    LEFT JOIN meta m2 ON hits.PDB_ID=m2.resolved_pdb_id AND hits.chain_ID_res2=m2.chain_id
    """
    result = db.execute(query, params).df()
    for bond in hbonds:
        rev = "-".join(bond.split("-")[::-1])
        result[bond] = result.apply(
            lambda row: next(
                (row[f"distance_hbond_{i}"] for i in range(1, 8)
                 if row[f"atoms_ID_hbond_{i}"] in (bond, rev)), None
            ), axis=1
        )
    return result, total


# ==================================================
# Full-result hydrogen-bond distance KDE (binned Gaussian KDE)
# ==================================================
@st.cache_data(show_spinner=False, max_entries=12)
def distance_distributions(bp, bonds):
    """Aggregate ALL matching pairs in DuckDB, without a large pandas download."""
    db = database()
    parts = bp.split("-")
    params = [bp, "-".join(parts[::-1])]
    predicates = ["base_pair IN (?, ?)"]
    for bond in bonds:
        rev = "-".join(bond.split("-")[::-1])
        predicates.append("(" + " OR ".join(
            f"atoms_ID_hbond_{i} IN (?, ?)" for i in range(1, 8)
        ) + ")")
        for _ in range(7):
            params.extend([bond, rev])
    where = " AND ".join(predicates)
    output = {}
    for bond in bonds:
        rev = "-".join(bond.split("-")[::-1])
        # Exactly one distance per base-pair observation for each requested bond.
        choices = "COALESCE(" + ", ".join(
            f"CASE WHEN atoms_ID_hbond_{i} IN (?, ?) "
            f"THEN TRY_CAST(distance_hbond_{i} AS DOUBLE) END"
            for i in range(1, 8)
        ) + ")"
        args = [v for _ in range(7) for v in (bond, rev)] + params
        query = f"""
            WITH matched AS (
                SELECT {choices} AS distance
                FROM read_parquet('{BP_FILE}')
                WHERE {where}
            )
            SELECT ROUND(distance / 0.02)::INTEGER AS bin,
                   COUNT(*) AS n
            FROM matched
            WHERE distance IS NOT NULL AND isfinite(distance) AND distance > 0
            GROUP BY 1 ORDER BY 1
        """
        output[bond] = db.execute(query, args).fetchall()
    return output


def show_distance_kde(bp, bonds):
    distributions = distance_distributions(bp, tuple(bonds))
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
            "Describe the hydrogen bonds you want",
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
    st.session_state.parsed_hbonds = []
    st.session_state.results = None
    st.session_state.result_count = 0

    if input_mode == "Natural language":
        if not hbond_description.strip():
            st.session_state.search_error = "Please describe at least one hydrogen bond."
        else:
            with st.spinner("Interpreting hydrogen-bond description..."):
                parsed_hbonds = parse_hbond_description_with_llm(bp, hbond_description)
                #st.write("LLM raw output:", parsed_hbonds)  # Debugging line to show raw LLM output
                if parsed_hbonds is not None:
                    parsed_hbonds = validate_hbonds(parsed_hbonds, bp)
                #st.write("LLM raw output:", parsed_hbonds)  # Debugging line to show cleaned LLM output

            if parsed_hbonds is None:
                # The API failure message was already recorded.
                pass
            elif not parsed_hbonds:
                st.session_state.search_error = (
                    "Could not interpret a valid hydrogen-bond pattern from your description."
                )
            else:
                st.session_state.parsed_hbonds = parsed_hbonds
                with st.spinner("Searching base-pair database..."):
                    st.session_state.results, st.session_state.result_count = search_pairs(bp, parsed_hbonds)

    else:
        parsed_hbonds = parse_manual_hbonds(bp, manual_hbonds_input)

        if not parsed_hbonds:
            st.session_state.search_error = (
                "Please enter valid hydrogen bonds like G.O6-C.N4, G.N1-C.N3."
            )
        else:
            st.session_state.parsed_hbonds = parsed_hbonds
            with st.spinner("Searching base-pair database..."):
                st.session_state.results, st.session_state.result_count = search_pairs(bp, parsed_hbonds)


# ==================================================
# Display parse/search status
# ==================================================
if st.session_state.search_error:
    st.warning(st.session_state.search_error)

if st.session_state.parsed_hbonds:
    st.markdown(
        f"**Interpreted hydrogen bonds:** {', '.join(st.session_state.parsed_hbonds)}"
    )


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
            key="bp_results_table",
        )

        try:
            show_distance_kde(bp, st.session_state.parsed_hbonds)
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