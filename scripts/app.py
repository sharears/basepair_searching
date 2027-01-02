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
from threading import Lock
import pyarrow.parquet as pq
from PIL import Image
import base64
import py3Dmol
from groq import Groq
from database_overview import (cell_predicate, load_overview, selected_cell,
                               method_chart, heatmap_chart, heatmap_table, heatmap_png,
                               PALETTES, DEFAULT_PALETTE, LW_REFERENCE)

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
    /* Change only the displayed base-pair value (React Aria selectbox).
       The opened menu options and widget label are separate elements. */
    .st-key-bp_select [data-testid="stSelectbox"] input[role="combobox"] {
        font-size: 21px !important;
    }
    .st-key-input_mode [data-testid="stRadio"] label,
    .st-key-input_mode [data-testid="stRadio"] label *,
    .st-key-input_mode [role="radiogroup"] label,
    .st-key-input_mode [role="radiogroup"] label * {
        font-size: 24px !important;
    }
    .st-key-hbond_description textarea,
    .st-key-hbond_description textarea::placeholder {
        font-size: 24px !important;
        line-height: 1.45 !important;
    }

    /* Equal side columns keep the title centered; the guide opens over the page. */
    .app-title {
        font-family: Arial, sans-serif;
        font-size: 36px;
        color: #09877f;
        color: light-dark(#087F78, #2DD4BF);
        text-align: center;
        line-height: 1.25;
    }
    .st-key-home_header [data-testid="stMarkdownContainer"]:has(.app-title) {
        margin-bottom: 0 !important;
    }
    .header-divider {
        height: 1px;
        margin: 2px 0 4px;
        background: color-mix(in srgb, currentColor 19%, transparent);
    }
    .database-metrics {
        display: grid;
        grid-template-columns: repeat(2, minmax(0, 1fr));
        gap: 14px;
        margin: 0 0 4px;
    }
    .database-stat {
        min-width: 0;
        padding: 16px 20px;
        border: 1px solid color-mix(in srgb, currentColor 15%, transparent);
        border-left: 4px solid #0d9488;
        border-radius: 12px;
        background: color-mix(in srgb, #0d9488 8%, transparent);
    }
    .database-stat-value {
        color: #09877f;
        color: light-dark(#087F78, #2DD4BF);
        font-size: clamp(25px, 3.2vw, 36px);
        line-height: 1.2;
        font-weight: 700;
        font-variant-numeric: tabular-nums;
    }
    .database-stat-label {
        font-size: 18px;
        line-height: 1.35;
        font-weight: 500;
        margin-top: 5px;
    }
    [data-testid="stMarkdownContainer"]:has(.header-divider),
    [data-testid="stMarkdownContainer"]:has(.database-metrics) {
        margin-bottom: 0 !important;
    }
    .st-key-home_guide {
        align-items: flex-end !important;
    }
    .st-key-home_guide [data-testid="stPopover"] {
        width: fit-content !important;
        max-width: 100%;
        margin-left: auto !important;
    }
    .st-key-home_guide [data-testid="stPopover"] button {
        width: auto !important;
        min-height: 2.4rem !important;
        padding: 0.3rem 0.65rem !important;
        white-space: nowrap;
    }
    .st-key-home_guide [data-testid="stPopover"] button,
    .st-key-home_guide [data-testid="stPopover"] button * {
        font-size: 18px !important;
        line-height: 1.25 !important;
        font-weight: 600 !important;
    }
    /* Preserve the larger Search action. */
    .st-key-search_button [data-testid="stButton"] button,
    .st-key-search_button [data-testid="stButton"] button * {
        font-size: 24px !important;
        line-height: 1.25 !important;
        font-weight: 600 !important;
    }
    .st-key-search_button [data-testid="stButton"] button {
        width: auto !important;
        min-height: 2.75rem !important;
        padding: 0.35rem 0.85rem !important;
    }
    /* Consistent panel rhythm, surfaces and compact action buttons. */
    .st-key-overview_method_panel,
    .st-key-overview_geometry_panel {
        background-color: color-mix(in srgb, currentColor 2.5%, transparent);
        border-radius: 0.75rem;
        min-width: 0;
    }
    .st-key-search_criteria_panel {
        background-color: color-mix(in srgb, #0d9488 7%, transparent);
        border-radius: 0.75rem;
        gap: 1rem !important;
    }
    .st-key-search_criteria_panel h3 {
        margin-bottom: 0.15rem;
    }
    .st-key-home_guide [data-testid="stPopover"] button,
    .st-key-search_button [data-testid="stButton"] button {
        background-color: color-mix(in srgb, #2DD4BF 8%, transparent) !important;
        border: 1px solid light-dark(#83B6B4, #527F80) !important;
    }
    .st-key-home_guide [data-testid="stPopover"] button:hover,
    .st-key-search_button [data-testid="stButton"] button:hover {
        border-color: light-dark(#087F78, #2DD4BF) !important;
    }
    /* Overview-only typography; leave the two chart headings unchanged. */
    .st-key-database_overview [data-testid="stExpander"] summary {
        background-color: color-mix(in srgb, currentColor 5%, transparent) !important;
    }
    .st-key-database_overview [data-testid="stExpander"] summary [data-testid="stMarkdownContainer"] p,
    .st-key-database_overview [data-testid="stExpander"] summary p {
        font-size: 1.75rem !important;
        font-weight: 600 !important;
        line-height: 1.3 !important;
    }
    .st-key-database_overview [data-testid="stCaptionContainer"],
    .st-key-database_overview [data-testid="stCaptionContainer"] * {
        font-size: 19px !important;
        line-height: 1.5 !important;
    }
    .st-key-overview_selection_message [data-testid="stAlert"] p {
        font-size: 21px !important;
        line-height: 1.45 !important;
    }
    .st-key-database_overview [data-testid="stWidgetLabel"] *,
    .st-key-database_overview [data-testid="stToggle"] label p,
    .st-key-database_overview [data-testid="stRadio"] label *,
    .st-key-database_overview [data-testid="stDownloadButton"] button *,
    .st-key-database_overview [role="combobox"],
    .st-key-database_overview [role="combobox"] * {
        font-size: 18px !important;
    }
    .st-key-database_overview [data-testid="stCaptionContainer"] a {
        color: light-dark(#08756D, #5EEAD4) !important;
    }
    .st-key-overview_summary [data-testid="stCaptionContainer"],
    .st-key-overview_summary [data-testid="stCaptionContainer"] * {
        font-size: 21px !important;
    }
    #vg-tooltip-element,
    #vg-tooltip-element td {
        font-size: 17px !important;
        line-height: 1.4 !important;
    }
    .st-key-overview_heatmap_scroll,
    .st-key-overview_method_scroll {
        width: 100% !important;
        max-width: 100% !important;
        min-width: 0 !important;
        overflow-x: auto !important;
        overscroll-behavior-x: contain;
    }
    .st-key-overview_heatmap_scroll [data-testid="stElementContainer"],
    .st-key-overview_heatmap_scroll [data-testid="stVegaLiteChart"] {
        min-width: 1080px;
    }
    .st-key-overview_method_scroll [data-testid="stElementContainer"],
    .st-key-overview_method_scroll [data-testid="stVegaLiteChart"] {
        min-width: 590px;
    }
    /* Keep bar-count labels readable when the native theme changes immediately. */
    .st-key-overview_method_scroll svg .mark-text text {
        fill: currentColor !important;
    }
    .st-key-database_overview [data-testid="stElementToolbar"] {
        opacity: 1 !important;
        visibility: visible !important;
    }
    .overview-scroll-hint, .overview-method-hint {
        display: none;
    }
    @media (max-width: 1120px) {
        .overview-scroll-hint {
            display: block;
            font-size: 16px;
            color: currentColor;
        }
    }
    /* Let only wide scientific charts/tables scroll, not the whole page. */
    @media (max-width: 700px) {
        .overview-method-hint { display: block; font-size: 16px; color: currentColor; }
        [data-testid="stMainBlockContainer"] {
            padding-left: 0.75rem !important;
            padding-right: 0.75rem !important;
        }
        [data-testid="stMainBlockContainer"] [data-testid="stHorizontalBlock"] {
            flex-wrap: wrap !important;
            gap: 0.65rem !important;
        }
        [data-testid="stMainBlockContainer"] [data-testid="stHorizontalBlock"] > [data-testid="stColumn"] {
            flex: 1 1 100% !important;
            min-width: 0 !important;
            width: 100% !important;
        }
        .st-key-home_header [data-testid="stHorizontalBlock"] > [data-testid="stColumn"]:first-child {
            display: none !important;
        }
        .app-title { font-size: 30px; }
        .database-metrics { gap: 9px; }
        .database-stat { padding: 12px 10px; }
        .database-stat-value { font-size: clamp(21px, 6vw, 30px); }
        .database-stat-label { font-size: 15px; }
        .st-key-home_guide [data-testid="stPopover"] button {
            min-height: 2.65rem !important;
        }
        .st-key-search_button [data-testid="stButton"] button * {
            font-size: 19px !important;
        }
        [data-testid="stWidgetLabel"] *,
        .st-key-input_mode [data-testid="stRadio"] label *,
        .st-key-hbond_description textarea,
        .st-key-hbond_description textarea::placeholder {
            font-size: 18px !important;
        }
        div[role="listbox"] *, div[role="combobox"] {
            font-size: 18px !important;
        }
        [data-testid="stRadio"] [role="radiogroup"] {
            flex-wrap: wrap !important;
        }
        .st-key-database_overview [data-testid="stCaptionContainer"] *,
        .st-key-overview_summary [data-testid="stCaptionContainer"] * {
            font-size: 17px !important;
        }
        .st-key-overview_selection_message [data-testid="stAlert"] p {
            font-size: 18px !important;
        }
        .st-key-database_overview [data-testid="stExpander"] summary p,
        .st-key-search_criteria_panel h3 {
            font-size: 24px !important;
        }
        [data-testid="stMarkdownContainer"] {
            overflow-wrap: anywhere;
        }
    }
    .st-key-overview_heatmap_scroll svg .mark-text,
    .st-key-overview_heatmap_scroll svg .mark-text * {
        pointer-events: none !important;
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
Selected base pair: {bp} (All means any base pair). Allowed atoms: {ALLOWED_ATOMS}.
Hydrogen bonds are optional if the user describes molecule identities or other filters.
Recognize tRNA and mRNA pairs, including tRNA-Phe, tRNA-alanine, mRNA fragment, transfer RNA, and messenger RNA.
Map those to molecule1 and molecule2, without imposing an order.
Do not invent hydrogen bonds when the user did not request any.
Return an object with keys:
hbonds (list of atom pairs such as G.O6-U.N3),
chain_relation (null/same/different),
rna_type (null/string), rna_scope (either/both),
molecule1 (null/string), molecule2 (null/string),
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
            model=MODEL_NAME,
            temperature=0,
            reasoning_effort="low",
            max_completion_tokens=4096,
            response_format={"type": "json_object"},
            messages=[{"role": "system", "content": "Return one valid JSON object only."},
                      {"role": "user", "content": prompt}])
        choice = response.choices[0]
        raw = (choice.message.content or "").strip()
        if not raw:
            raise ValueError(
                "The model returned no JSON response"
                + (f" (finish reason: {choice.finish_reason})" if choice.finish_reason else "")
                + ". Please retry the search."
            )
        raw = re.sub(r"^`{3}(?:json)?\s*|\s*`{3}$", "", raw).strip()
        parsed = json.loads(raw)
        if not isinstance(parsed, dict):
            raise ValueError("Expected JSON object")
        return parsed
    except Exception as exc:
        st.session_state.search_error = f"LLM interpretation failed: {exc}"
        return None


def validate_search(parsed, bp):
    allowed = {"hbonds", "chain_relation", "rna_type", "rna_scope",
               "molecule1", "molecule2",
               "organism", "organism_scope", "experimental_method",
               "exclude_method", "resolution_min", "resolution_max",
               "residue1_index", "residue2_index", "unsupported"}
    if set(parsed) - allowed:
        raise ValueError("The interpretation contains unknown conditions.")
    if parsed.get("unsupported"):
        raise ValueError("Unsupported conditions: " + ", ".join(map(str, parsed["unsupported"])))
    raw = parsed.get("hbonds")
    if not isinstance(raw, list):
        raise ValueError("Hydrogen bonds must be a list (possibly empty).")
    if not raw and not any(parsed.get(k) for k in ("molecule1", "molecule2", "rna_type", "organism", "chain_relation", "experimental_method", "residue1_index", "residue2_index")):
        raise ValueError("Describe at least one hydrogen bond or biological/structural condition.")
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
    parts = [f"Base pair: {bp}", "Hydrogen bonds: " + (", ".join(bonds) if bonds else "Any")]
    if criteria.get("chain_relation"):
        parts.append("Chains: " + criteria["chain_relation"])
    if criteria.get("molecule1") or criteria.get("molecule2"):
        parts.append("Molecules: " + " / ".join(str(criteria.get(k) or "Any") for k in ("molecule1", "molecule2")))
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
    params = []
    terms = []
    criteria = st.session_state.get("query_criteria") or {}
    if criteria.get("overview_pair") and criteria.get("overview_lw"):
        predicate, values = cell_predicate(criteria["overview_pair"], criteria["overview_lw"])
        terms.append(predicate)
        params.extend(values)
    elif bp != "All":
        terms.append("base_pair IN (?, ?)")
        params.extend([bp, "-".join(bp.split("-")[::-1])])
    for bond in hbonds:
        reverse = "-".join(bond.split("-")[::-1])
        terms.append("(" + " OR ".join(
            f"atoms_ID_hbond_{i} IN (?, ?)" for i in range(1, 8)
        ) + ")")
        params.extend([v for _ in range(7) for v in (bond, reverse)])
    base_where = " AND ".join(terms) if terms else "TRUE"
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
    # Match molecule annotations in either orientation.
    def molecule_pattern(name):
        value = str(name).strip().lower()
        if value in ("trna", "transfer rna", "transfer-rna"):
            return r"(^|[^a-z])(?:t[ -]?rna|transfer[ -]?rna)([^a-z]|$)"
        if value in ("mrna", "messenger rna", "messenger-rna"):
            return r"(^|[^a-z])(?:m[ -]?rna|messenger[ -]?rna)([^a-z]|$)"
        return re.escape(value)

    def molecule_match(side, name):
        pattern = molecule_pattern(name)
        return (f"(regexp_matches(COALESCE(rna_identity_res{side}, ''), ?, 'i') "
                f"OR regexp_matches(COALESCE(rna_class_res{side}, ''), ?, 'i'))", [pattern, pattern])

    m1, m2 = criteria.get("molecule1"), criteria.get("molecule2")
    if m1 and m2:
        a1, p1 = molecule_match(1, m1)
        b2, p2 = molecule_match(2, m2)
        a2, p3 = molecule_match(2, m1)
        b1, p4 = molecule_match(1, m2)
        clauses.append(f"(({a1} AND {b2}) OR ({a2} AND {b1}))")
        params.extend(p1 + p2 + p3 + p4)
    elif m1 or m2:
        name = m1 or m2
        a1, p1 = molecule_match(1, name)
        a2, p2 = molecule_match(2, name)
        clauses.append(f"({a1} OR {a2})")
        params.extend(p1 + p2)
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
            SELECT matched.*, {select_meta}{(", " + ", ".join(bond_columns)) if bond_columns else ""}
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


# Shared color assignment for KDE curves and 3D hydrogen-bond annotations.
# Bond identity is orientation-independent (G.O6-U.N3 == U.N3-G.O6).
BOND_PALETTE = ["#e41a1c", "#377eb8", "#4daf4a", "#984ea3",
                "#ff7f00", "#a65628", "#f781bf", "#17becf"]

def bond_key(identity):
    return "-".join(sorted(str(identity).split("-")))

def bond_colors(identities):
    return {bond_key(bond): BOND_PALETTE[i % len(BOND_PALETTE)]
            for i, bond in enumerate(identities)}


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
    colors = bond_colors(bonds)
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
        ax.plot(x, density, linewidth=2, color=colors[bond_key(bond)], label=f"{bond} (n={n:,})")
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
def render_basepair_3d(pdb_id, chain1, resi1, icode1, chain2, resi2,
                       icode2, base1=None, base2=None, row=None, batch_rows=None):
    """3Dmol.js molecular viewer with picking, measurements and bond annotations."""
    import html
    import math
    from urllib.parse import quote

    def clean(value):
        if value is None or pd.isna(value):
            return ""
        return str(value).strip()

    def residue(chain, index, insertion, base):
        return {"chain": clean(chain), "resi": int(float(index)),
                "icode": clean(insertion), "base": clean(base)}

    residues = [residue(chain1, resi1, icode1, base1),
                residue(chain2, resi2, icode2, base2)]
    bonds = []
    colors = bond_colors(st.session_state.get("parsed_hbonds", []))
    if row is not None:
        for i in range(1, 8):
            identity = clean(row.get(f"atoms_ID_hbond_{i}"))
            if not identity or "-" not in identity:
                continue
            try:
                left, right = identity.split("-", 1)
                first_base, first_atom = left.split(".", 1)
                second_base, second_atom = right.split(".", 1)
                # Orient each recorded bond to the two selected residues.
                if first_base == residues[0]["base"] and second_base == residues[1]["base"]:
                    ends = [first_atom, second_atom]
                elif first_base == residues[1]["base"] and second_base == residues[0]["base"]:
                    ends = [second_atom, first_atom]
                else:
                    continue
                distance = row.get(f"distance_hbond_{i}")
                bonds.append({"atoms": ends, "color": colors.get(bond_key(identity), "#e41a1c"), "recorded": float(distance)
                              if pd.notna(distance) else None})
            except (ValueError, TypeError):
                continue

    if row is not None:
        for i, item in enumerate(residues, 1):
            item["rna_type"] = clean(row.get(f"rna_class_res{i}")) or clean(row.get(f"rna_identity_res{i}"))
            item["molecule"] = clean(row.get(f"molecule_cleaned_res{i}")) or clean(row.get(f"rna_identity_res{i}"))
    payload = {"pdb": clean(pdb_id).upper(), "residues": residues, "bonds": bonds, "batch": batch_rows or []}
    viewer_html = molecular_viewer_html(payload)
    st.components.v1.html(viewer_html, height=1160, scrolling=True)


def molecular_viewer_html(payload):
    """Standalone viewer; also used for links to shared individual base pairs."""
    import html
    import json
    safe = json.dumps(payload, allow_nan=False).replace("<", "\\u003c")
    return """
<!doctype html><html><head><meta charset="utf-8">
<script src="https://3Dmol.org/build/3Dmol-min.js"></script>
<script src="https://cdnjs.cloudflare.com/ajax/libs/jszip/3.10.1/jszip.min.js"></script>
<style>
:root{
  color-scheme:light dark;
  --page:light-dark(#F8FAFC,#101923);
  --surface:light-dark(#FFFFFF,#1C2B3A);
  --control:light-dark(#EDF3F5,#223141);
  --text:light-dark(#172B3B,#F1F5F9);
  --muted:light-dark(#475569,#CBD5E1);
  --border:light-dark(#C8D6DE,#405363);
  --teal:light-dark(#087F78,#2DD4BF);
  --purple:light-dark(#7E22CE,#D8A3FB);
  --blue:light-dark(#1D4ED8,#93C5FD);
}
body{font:15px system-ui,Arial;margin:0;color:var(--text);background:var(--page)}
.toolbar{display:flex;flex-wrap:wrap;gap:12px;align-items:center;padding:10px 5px;color:var(--text);font-size:15px}
button,select,input{font:inherit;color:var(--text);border:1px solid var(--border);border-radius:7px;padding:8px;background:var(--control)}
button{cursor:pointer;font-weight:550}
button:hover:not(:disabled),select:hover{border-color:var(--teal)}
button:disabled{opacity:.48;cursor:default}
button:focus-visible,select:focus-visible,input:focus-visible,summary:focus-visible{outline:2px solid var(--teal);outline-offset:2px}
button.active{background:color-mix(in srgb,var(--teal) 14%,var(--control));border-color:var(--teal)}
#viewer{height:510px;position:relative;border:1px solid var(--border);border-radius:10px;overflow:hidden}
#status{padding:10px 12px;margin:8px 0 12px;min-height:18px;color:var(--muted);background:var(--surface);border:1px solid var(--border);border-radius:8px;overflow-wrap:anywhere}
label{display:inline-flex;gap:6px;align-items:center;color:var(--text);font-weight:500}
input[type=checkbox]{accent-color:var(--teal)}
input[type=color]{padding:2px;min-height:31px}
#labelMenu{position:relative;display:inline-block}
#labelMenu summary{cursor:pointer;background:var(--control);color:var(--text);border:1px solid var(--border);border-radius:7px;padding:8px;list-style:none}
#labelMenu summary::-webkit-details-marker{display:none}
#labelChoices{position:absolute;z-index:30;top:100%;left:0;min-width:175px;padding:10px;background:var(--surface);border:1px solid var(--border);border-radius:8px;box-shadow:0 8px 20px #0003}
#labelChoices label{display:flex;white-space:nowrap;margin:7px 0;font-size:14px}
.control-group{--accent:var(--teal);border:1px solid var(--border);border-left:4px solid var(--accent);border-radius:11px;margin:0 0 12px;padding:12px 14px;background:var(--surface)}
.measure-controls,#measurementPanel{--accent:var(--purple)}
#batchPanel{--accent:var(--blue)}
.group-heading{display:flex;flex-wrap:wrap;gap:6px 12px;align-items:baseline;font-size:18px;font-weight:700;color:var(--accent);padding:0 2px 8px;border-bottom:1px solid var(--border);margin-bottom:7px}
.group-heading span{font-size:13px;font-weight:400;color:var(--muted)}
.control-group .toolbar{padding:6px 2px;gap:10px}
#measurementList{padding:6px;color:var(--text);font-size:15px}
#batchProgress{color:var(--muted);font-size:13px}
#batchCount{color:inherit;font-weight:600}
#saveMeasure,#batchClips,#batchMeasure,#export{border-color:var(--accent)}
#measurementList>div{flex-wrap:wrap}
*{box-sizing:border-box}
@media(max-width:700px){
  .control-group{padding:8px}
  .toolbar{gap:8px}
  .toolbar > *, #measurementList input, #measurementList button{max-width:100%}
  .toolbar button,.toolbar select,.toolbar input:not([type=checkbox]):not([type=color]){min-height:42px}
  #labelChoices{max-width:calc(100vw - 28px)}
  #viewer{height: min(510px, max(300px, 66vh))}
  #measurementList,#batchChart{overflow-x:auto;overflow-wrap:anywhere}
  .group-heading span{display:inline-block}
}
@media(max-width:480px){
  .toolbar label{flex-wrap:wrap}
}

</style>
<script>
// The HTML viewer is an iframe, not a native Streamlit widget. Follow the
// hosting app's chosen color scheme without rebuilding its molecular model,
// clearing measurements, or changing the independent canvas-background control.
try {
  const hostFrame = window.frameElement;
  const hostApp = hostFrame && hostFrame.closest('[data-testid="stApp"]');
  if (hostApp) {
    const followTheme = () => {
      const scheme = window.parent.getComputedStyle(hostApp).colorScheme;
      if (scheme === 'light' || scheme === 'dark') document.documentElement.style.colorScheme = scheme;
    };
    followTheme();
    new MutationObserver(followTheme).observe(hostApp, {attributes:true, attributeFilter:['class','style']});
  }
} catch (_) {
  // Sandboxed external embeds fall back to the browser's color preference.
}
</script></head><body>
<div class="control-group visualization-controls">
  <div class="group-heading">1. Visualization <span>Choose what to display</span></div>
  <div class="toolbar"><button id="resetViewer" type="button" title="Restore default display, colors, labels, clipping and camera view. Search results and saved measurements stay unchanged.">Reset Viewer</button></div>
  <div class="toolbar">
    <label>Show <select id="context" title="Base pair only shows the two selected residues; Nearby atoms includes individual atoms within the cutoff; Nearby residues includes entire residues with at least one atom inside the cutoff."><option value="pair">Base pair only</option>
    <option value="atoms">Nearby atoms</option><option value="residues">Nearby residues</option></select></label>
    <label id="radiusLabel" style="display:none">Within <input type="number" id="radius" title="Maximum atom-to-atom distance from either base-pair residue, in angstroms." min="0.5" max="50" step="0.5" value="5" style="width:65px"> Å</label>
    <label>Residue labels</label><details id="labelMenu" title="Choose which residue identifiers and molecule annotations appear in the 3D view."><summary>Choose fields ▾</summary>
      <div id="labelChoices">
        <label><input type="checkbox" value="chain"> Chain ID</label>
        <label><input type="checkbox" value="base"> Residue ID</label>
        <label><input type="checkbox" value="resi"> Residue index</label>
        <label><input type="checkbox" value="rna_type"> RNA type</label>
        <label><input type="checkbox" value="molecule"> Molecule</label>
      </div></details>
    <label><input type="checkbox" id="hb" title="Show or hide the recorded hydrogen bonds." checked> H bonds</label>
    <label><input type="checkbox" id="labels" title="Show measured hydrogen-bond distances in angstroms."> Distance labels</label>
    <label>Style <select id="style" title="Choose sticks, ball-and-stick, or spheres for the selected base pair."><option value="stick">Sticks</option>
    <option value="ball">Ball and stick</option><option value="sphere">Spheres</option></select></label>
    <label>Residue color <input type="color" id="color" title="Color of the first selected base-pair residue." value="#21a36c"></label>
    <label>Bond color <input type="color" id="bondColor" title="Default color used for hydrogen-bond annotations." value="#e41a1c"></label>
    <label>Background <select id="viewerBackground" title="Switch the molecular viewer background between white and black."><option value="white">White</option><option value="black">Black</option></select></label>
  </div>
</div>
<div class="control-group measure-controls">
  <div class="group-heading">2. Measurements <span>Click atoms in the viewer to measure</span></div>
  <div class="toolbar">
    <label>Pick <select id="mode" title="Select an atom or choose 2, 3, or 4 atoms to measure a distance, angle, or dihedral."><option value="select">Select atom</option>
    <option value="distance">Distance (2 atoms)</option>
    <option value="angle">Angle (3 atoms)</option><option value="dihedral">Dihedral (4 atoms)</option></select></label>
    <button id="reset" title="Clear current atom picks, not saved measurements.">Reset picks</button>
    <button id="saveMeasure" title="Save the current measurement for batch analysis." disabled>Add current measurement</button>
    <button id="clearMeasures" title="Remove all saved measurement definitions.">Clear saved measurements</button>
  </div>
</div>
<div id="viewer"></div><div id="status">Loading molecular structure…</div>
<div class="control-group" id="measurementPanel">
  <div class="group-heading">Saved measurements <span>Rename or remove measurements before batch analysis</span></div>
  <div id="measurementList">No measurements saved.</div>
</div>
<div class="control-group" id="batchPanel">
  <div class="group-heading">3. Export &amp; batch analysis <span><span id="batchCount">0</span> displayed matches</span></div>
  <div class="toolbar">
    <label>Structure format <select id="exportFormat"><option value="pdb">PDB (.pdb)</option>
    <option value="cif">mmCIF (.cif)</option></select></label>
    <button id="export" title="Download the atoms currently visible in the viewer.">Download visible structure</button>
    <button id="png">Save PNG</button>
    <button id="share" title="Copy a link preserving the current visualization settings.">Copy share link</button>
  </div>
  <div class="toolbar">
    <label>Batch format <select id="batchFormat"><option value="cif">mmCIF</option><option value="pdb">PDB</option></select></label>
    <button id="batchClips" title="Download a ZIP containing the selected neighborhood for every displayed match.">Download clipped structures (ZIP)</button>
    <button id="batchMeasure" title="Apply all saved measurements to every displayed match." disabled>Calculate saved measurements for all</button>
    <button id="batchCsv" style="display:none">Download measurement CSV</button>
  </div>
  <div class="toolbar">
    <button id="exportMeasures">Export measurement list</button>
    <label>Import measurement list <input type="file" id="importMeasures" accept=".json,application/json" style="max-width:200px"></label>
  </div>
  <div id="batchProgress" role="status"></div>
  <div id="batchChart" style="font-size:13px"></div>
</div>
<script>
const data = __DATA__;
const status = document.getElementById('status');
const viewer = $3Dmol.createViewer(document.getElementById('viewer'), {backgroundColor:'white'});
const mode = document.getElementById('mode');
let model, picked=[], measurementShapes=[], measurementLabels=[], pickShapes=[];
let bondAnnotations=[], bondLabels=[], residueAnnotations=[], visibleAtoms=[];
const measurementColor='#c026d3';
let measurementDefinition=null,batchResults=[],batchBusy=false;
let savedMeasurements=[];
const chainMetadata=new Map();
const initialColors = ['#21a36c','#c87927'];
if(data.settings){
  document.getElementById('color').value=data.settings.color||initialColors[0];
  document.getElementById('bondColor').value=data.settings.bondColor||'#e41a1c';
  document.getElementById('style').value=data.settings.style||'stick';
  document.getElementById('viewerBackground').value=data.settings.background==='black'?'black':'white';
  document.getElementById('hb').checked=data.settings.hb!==false;
  document.getElementById('labels').checked=!!data.settings.labels;
  if(Array.isArray(data.settings.resLabels))
    [...document.querySelectorAll('#labelChoices input')].forEach(o=>o.checked=data.settings.resLabels.includes(o.value));
  if(['pair','atoms','residues'].includes(data.settings.context))
    document.getElementById('context').value=data.settings.context;
  if(Number.isFinite(Number(data.settings.radius)))
    document.getElementById('radius').value=Math.min(50,Math.max(0.5,Number(data.settings.radius)));
}
function setViewerBackground(){
  viewer.setBackgroundColor(document.getElementById('viewerBackground').value);
  viewer.render();
}
setViewerBackground();

function resetViewer(){
  const defaults={context:'pair',radius:5,style:'stick',color:'#21a36c',bondColor:'#e41a1c',viewerBackground:'white',hb:true,labels:false};
  for(const [id,value] of Object.entries(defaults)){
    const el=document.getElementById(id);
    if(el.type==='checkbox')el.checked=value;else el.value=value;
  }
  document.querySelectorAll('#labelChoices input').forEach(el=>el.checked=false);
  document.getElementById('labelMenu').open=false;
  document.getElementById('mode').value='select';
  measurementDefinition=null;
  document.getElementById('saveMeasure').disabled=true;
  clearMeasurements();
  setViewerBackground();
  if(model){styleModel();drawBonds();viewer.zoomTo({or:data.residues.map(sel)});viewer.render();}
  status.textContent='Viewer defaults restored. Search results and saved measurements preserved.';
}
document.getElementById('resetViewer').addEventListener('click',resetViewer);
function sel(r){const o={chain:r.chain,resi:r.resi};if(r.icode)o.icode=r.icode;return o;}
function atoms(r){return model.selectedAtoms(sel(r));}
function atomFor(r,name){return atoms(r).find(a=>a.atom===name);}
function xyz(a){return {x:a.x,y:a.y,z:a.z};}
function dist(a,b){return Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);}
function measure(type,arr){
  if(type==='distance')return dist(arr[0],arr[1]);
  const diff=(a,b)=>[a.x-b.x,a.y-b.y,a.z-b.z];
  const dot=(a,b)=>a.reduce((v,x,i)=>v+x*b[i],0);
  const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  const norm=a=>Math.hypot(...a);
  if(type==='angle'){
    const u=diff(arr[0],arr[1]),v=diff(arr[2],arr[1]),d=norm(u)*norm(v);
    return d>1e-10?Math.acos(Math.max(-1,Math.min(1,dot(u,v)/d)))*180/Math.PI:NaN;
  }
  const b0=diff(arr[0],arr[1]),b1=diff(arr[2],arr[1]),b2=diff(arr[3],arr[2]);
  const length=norm(b1);if(length<1e-10)return NaN;
  const axis=b1.map(x=>x/length);
  const v=b0.map((x,i)=>x-dot(b0,axis)*axis[i]);
  const w=b2.map((x,i)=>x-dot(b2,axis)*axis[i]);
  if(norm(v)<1e-10||norm(w)<1e-10)return NaN;
  return Math.atan2(dot(cross(axis,v),w),dot(v,w))*180/Math.PI;
}
function atomRole(a){
  const i=data.residues.findIndex(r=>r.chain===a.chain&&r.resi===a.resi&&(r.icode||'')===(a.icode||''));
  if(i>=0)return {role:i,atom:a.atom};
  return {chain:a.chain,resi:a.resi,icode:a.icode||'',atom:a.atom};
}
function clearPickShapes(){
  for(const x of pickShapes)viewer.removeShape(x);
  pickShapes=[];picked=[];
}
function clearMeasurements(){
  clearPickShapes();
  for(const x of measurementShapes)viewer.removeShape(x);
  for(const x of measurementLabels)viewer.removeLabel(x);
  measurementShapes=[];measurementLabels=[];
}
function drawBonds(report=false){
  // Each annotation layer owns its shapes AND labels. Never clear all labels:
  // residue identifiers and manual distance/angle/dihedral labels are independent.
  for(const x of bondAnnotations)viewer.removeShape(x);
  for(const x of bondLabels)viewer.removeLabel(x);
  bondAnnotations=[];bondLabels=[];
  const showStatus=report||status.textContent.includes(' recorded hydrogen bond(s) drawn.')||
    status.textContent.startsWith('Recorded hydrogen bonds hidden.');
  if(!model||!document.getElementById('hb').checked){
    if(model&&showStatus)status.textContent='Recorded hydrogen bonds hidden. Click atoms to inspect or measure.';
    viewer.render();return;
  }
  let drawn=0;
  for(const bond of data.bonds){
    const a=atomFor(data.residues[0],bond.atoms[0]);
    const b=atomFor(data.residues[1],bond.atoms[1]);
    if(!a||!b)continue;
    // 0.12 Å radius = 40% of the highlighted residue stick radius (0.30 Å).
    // Dashed cylinders are thicker and more visible than WebGL lines.
    const length=dist(a,b), dash=0.20, gap=0.13;
    if(!Number.isFinite(length)||length<=1e-10)continue;
    const direction={x:(b.x-a.x)/length,y:(b.y-a.y)/length,z:(b.z-a.z)/length};
    for(let t=0;t<length;t+=dash+gap){
      const end=Math.min(t+dash,length);
      const startPoint={x:a.x+direction.x*t,y:a.y+direction.y*t,z:a.z+direction.z*t};
      const endPoint={x:a.x+direction.x*end,y:a.y+direction.y*end,z:a.z+direction.z*end};
      bondAnnotations.push(viewer.addCylinder({start:startPoint,end:endPoint,
        radius:0.12,color:bond.color||document.getElementById('bondColor').value,
        opacity:0.85,fromCap:1,toCap:1}));
    }
    if(document.getElementById('labels').checked){
      const mid={x:(a.x+b.x)/2,y:(a.y+b.y)/2,z:(a.z+b.z)/2};
      bondLabels.push(viewer.addLabel(dist(a,b).toFixed(2)+' Å',{position:mid,fontSize:11,
        fontColor:'black',backgroundColor:'white',backgroundOpacity:0.75}));
    }
    drawn++;
  }
  if(showStatus)status.textContent=drawn+' recorded hydrogen bond(s) drawn. Click atoms to inspect or measure.';
  viewer.render();
}
function labelFields(){return [...document.querySelectorAll('#labelChoices input:checked')].map(o=>o.value);}
function drawResidueLabels(){
  residueAnnotations.forEach(x=>viewer.removeLabel(x));residueAnnotations=[];
  const fields=labelFields();
  if(!fields.length)return;
  const groups=new Map();
  for(const a of visibleAtoms){
    const key=JSON.stringify([a.chain,a.resi,a.icode||'']);
    if(!groups.has(key))groups.set(key,[]);
    groups.get(key).push(a);
  }
  for(const group of groups.values()){
    const a=group[0];
    const info=data.residues.find(r=>r.chain===a.chain&&r.resi===a.resi&&(r.icode||'')===(a.icode||''))||{};
    const metadata=chainMetadata.get(a.chain)||{};
    const values={chain:a.chain,base:info.base||a.resn,resi:a.resi,
      rna_type:info.rna_type||metadata.rna_type||'',molecule:info.molecule||metadata.molecule||''};
    const label=fields.map(f=>values[f]).filter(v=>v!==undefined&&v!==null&&String(v).trim()).join(' | ');
    if(!label)continue;
    const center={x:group.reduce((n,b)=>n+b.x,0)/group.length,
      y:group.reduce((n,b)=>n+b.y,0)/group.length,
      z:group.reduce((n,b)=>n+b.z,0)/group.length};
    residueAnnotations.push(viewer.addLabel(label,{position:center,fontSize:19,
      fontColor:'#16213a',backgroundColor:'white',backgroundOpacity:0.8}));
  }
}
function saveText(text,extension){
  const url=URL.createObjectURL(new Blob([text],{type:'text/plain'}));
  const link=document.createElement('a');
  link.href=url;link.download=data.pdb+'_visible_basepair.'+extension;link.click();
  setTimeout(()=>URL.revokeObjectURL(url),1000);
}
function pdbExport(atoms){
  const chains=new Map(),alphabet='ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789';
  const lines=['REMARK 999 VISIBLE ATOMS EXPORTED FROM RNA BASE PAIR EXPLORER'];
  atoms.forEach((a,i)=>{
    if(!chains.has(a.chain)){
      if(chains.size>=alphabet.length)throw Error('Too many chains for PDB; use mmCIF.');
      chains.set(a.chain,alphabet[chains.size]);
    }
    if(i>=99999||a.resi>9999||a.resi< -999)throw Error('PDB numbering limit exceeded; use mmCIF.');
    const element=String(a.elem||a.element||'').slice(0,2).toUpperCase().padStart(2);
    lines.push('ATOM  '+String(i+1).padStart(5)+' '+String(a.atom||'').slice(0,4).padStart(4)+
      ' '+String(a.resn||'UNK').slice(0,3).padStart(3)+' '+chains.get(a.chain)+
      String(a.resi).padStart(4)+(a.icode||' ').slice(0,1)+'   '+
      Number(a.x).toFixed(3).padStart(8)+Number(a.y).toFixed(3).padStart(8)+
      Number(a.z).toFixed(3).padStart(8)+'  1.00  0.00          '+element);
  });
  for(const [original,mapped] of chains)lines.splice(1,0,'REMARK 999 CHAIN '+mapped+' = '+original);
  return lines.join('\\n')+'\\nEND\\n';
}
function cifExport(atoms){
  const headers=['group_PDB','id','type_symbol','label_atom_id','label_comp_id',
    'label_asym_id','label_seq_id','pdbx_PDB_ins_code','Cartn_x','Cartn_y','Cartn_z',
    'occupancy','B_iso_or_equiv','auth_asym_id','auth_seq_id','auth_comp_id','auth_atom_id','pdbx_PDB_model_num'];
  const lines=['data_visible_base_pair','#','loop_',...headers.map(h=>'_atom_site.'+h)];
  const quote=v=>{const t=String(v===undefined||v===null?'?':v);return /^[A-Za-z0-9_.+-]+$/.test(t)?t:JSON.stringify(t);};
  atoms.forEach((a,i)=>{
    const v=['ATOM',i+1,a.elem||a.element||'?',a.atom||'?',a.resn||'UNK',a.chain||'?',
      a.resi,a.icode||'?',Number(a.x).toFixed(3),Number(a.y).toFixed(3),
      Number(a.z).toFixed(3),1,0,a.chain||'?',a.resi,a.resn||'UNK',a.atom||'?',1];
    lines.push(v.map(quote).join(' '));
  });
  return lines.join('\\n')+'\\n#\\n';
}
function styleModel(){
  if(!model)return;
  const type=document.getElementById('style').value;
  const context=document.getElementById('context').value;
  const radiusInput=document.getElementById('radius');
  const radius=Math.min(50,Math.max(0.5,Number(radiusInput.value)||5));
  radiusInput.value=radius;
  document.getElementById('radiusLabel').style.display=context==='pair'?'none':'inline-flex';
  // Hide all atoms first. Never render the entire structure as background.
  viewer.setStyle({},{});
  const centers=data.residues.flatMap(r=>atoms(r));
  const cutoff2=radius*radius;
  function nearby(a){
    return centers.some(c=>{
      const dx=a.x-c.x,dy=a.y-c.y,dz=a.z-c.z;
      return dx*dx+dy*dy+dz*dz<=cutoff2;
    });
  }
  let surrounding=[];
  if(context!=='pair'&&centers.length){
    const all=model.selectedAtoms({});
    const centerIndices=new Set(centers.map(a=>a.index));
    const nearbyAtoms=all.filter(a=>!centerIndices.has(a.index)&&nearby(a));
    if(context==='atoms'){
      surrounding=nearbyAtoms;
    }else{
      const residueKeys=new Set(nearbyAtoms.map(a=>
        JSON.stringify([a.chain,a.resi,a.icode||'',a.model||0])));
      surrounding=all.filter(a=>residueKeys.has(
        JSON.stringify([a.chain,a.resi,a.icode||'',a.model||0]))
        &&!centerIndices.has(a.index));
    }
    // Atom index selection avoids leaking styles to unrelated residues.
    if(surrounding.length){
      viewer.setStyle({index:surrounding.map(a=>a.index)},
        {stick:{radius:0.11,color:'#a5aab2'}});
    }
    status.textContent=surrounding.length+' nearby atoms displayed within '+radius+' Å.';
  }
  visibleAtoms=[...new Map(centers.map(a=>[a.index,a])).values()];
  if(context!=='pair')
    visibleAtoms=[...new Map([...visibleAtoms,...surrounding].map(a=>[a.index,a])).values()];
  data.residues.forEach((r,i)=>{
    const c=i===0?document.getElementById('color').value:initialColors[i];
    if(type==='sphere')viewer.setStyle(sel(r),{sphere:{scale:0.30,color:c}});
    else if(type==='ball')viewer.setStyle(sel(r),{stick:{radius:0.18,color:c},sphere:{scale:0.24,color:c}});
    else viewer.setStyle(sel(r),{stick:{radius:0.30,color:c}});
  });
  drawResidueLabels();
  viewer.render();
}
function measurementCylinder(a,b,radius=0.18){
  if(dist(a,b)<=1e-10)return;
  measurementShapes.push(viewer.addCylinder({start:xyz(a),end:xyz(b),
    radius,color:measurementColor,opacity:1,fromCap:1,toCap:1}));
}
function drawAngleArc(a,b,c){
  // Draw the actual angle at the middle atom, not a screen-space approximation.
  const u=[a.x-b.x,a.y-b.y,a.z-b.z],v=[c.x-b.x,c.y-b.y,c.z-b.z];
  const lu=Math.hypot(...u),lv=Math.hypot(...v);
  if(lu<=1e-10||lv<=1e-10)return xyz(b);
  const e=u.map(x=>x/lu);
  const dot=Math.max(-1,Math.min(1,e.reduce((sum,x,i)=>sum+x*v[i]/lv,0)));
  const theta=Math.acos(dot);
  let perpendicular=v.map((x,i)=>x/lv-dot*e[i]);
  let n=Math.hypot(...perpendicular);
  if(n<=1e-10){
    // Opposite/parallel vectors need a stable perpendicular for the arc plane.
    const reference=Math.abs(e[0])<0.8?[1,0,0]:[0,1,0];
    const projection=e.reduce((sum,x,i)=>sum+x*reference[i],0);
    perpendicular=reference.map((x,i)=>x-projection*e[i]);
    n=Math.hypot(...perpendicular);
  }
  const f=perpendicular.map(x=>x/n);
  function point(t,r){
    const offset=e.map((x,i)=>r*(x*Math.cos(t)+f[i]*Math.sin(t)));
    return {x:b.x+offset[0],y:b.y+offset[1],z:b.z+offset[2]};
  }
  const radius=Math.min(1.1,0.42*Math.min(lu,lv));
  const steps=Math.max(2,Math.ceil(theta*9));
  for(let i=0;i<steps;i++)measurementCylinder(point(theta*i/steps,radius),
    point(theta*(i+1)/steps,radius),0.105);
  return point(theta/2,radius+0.45);
}
function drawMeasurement(type,arr,value){
  // Real 3D cylinders keep their visible thickness across platforms (WebGL
  // lines are often restricted to one pixel). Manual measurements are purple
  // to distinguish them from the existing dashed hydrogen-bond annotations.
  for(let i=1;i<arr.length;i++)measurementCylinder(arr[i-1],arr[i]);
  let position;
  if(type==='angle')position=drawAngleArc(arr[0],arr[1],arr[2]);
  else{
    const a=arr[type==='distance'?0:1],b=arr[type==='distance'?1:2];
    position={x:(a.x+b.x)/2,y:(a.y+b.y)/2,z:(a.z+b.z)/2};
  }
  if(Number.isFinite(value)){
    const unit=type==='distance'?' Å':'°';
    measurementLabels.push(viewer.addLabel(value.toFixed(3)+unit,{
      position,fontSize:19,fontColor:'#ffffff',backgroundColor:'#32123c',
      backgroundOpacity:0.96,borderColor:measurementColor,borderThickness:2,
      inFront:true,alignment:'bottomCenter',screenOffset:{x:0,y:-8,z:0}}));
  }
}
function handlePick(atom){
  const label=atom.chain+':'+atom.resi+' '+atom.atom;
  if(mode.value==='select'){
    clearPickShapes();picked=[atom];status.textContent='Selected '+label;
    pickShapes.push(viewer.addSphere({center:xyz(atom),radius:0.43,color:'#ed3f62',opacity:0.65}));
    viewer.render();return;
  }
  const type=mode.value,target=type==='dihedral'?4:type==='angle'?3:2;
  picked.push(atom);
  pickShapes.push(viewer.addSphere({center:xyz(atom),radius:0.43,color:measurementColor,opacity:0.65}));
  status.textContent='Picked '+picked.length+'/'+target+': '+label;
  if(picked.length===target){
    const value=measure(type,picked);
    drawMeasurement(type,picked,value);
    const unit=type==='distance'?' Å':'°';
    status.textContent=type+' ('+picked.map(a=>a.atom).join('–')+'): '+(Number.isFinite(value)?value.toFixed(3)+unit:'undefined geometry');
    measurementDefinition={type,atoms:picked.map(atomRole)};
    document.getElementById('saveMeasure').disabled=false;
    document.getElementById('batchMeasure').disabled=!savedMeasurements.length||!(data.batch||[]).length;
    clearPickShapes();
  }
  viewer.render();
}
async function loadChainMetadata(){
  // RCSB polymer-entity metadata supplies molecule identity for surrounding chains.
  // Search-row metadata remains authoritative for the two selected residues.
  try{
    const base='https://data.rcsb.org/rest/v1/core/';
    const response=await fetch(base+'entry/'+encodeURIComponent(data.pdb));
    if(!response.ok)return;
    const entry=await response.json();
    const ids=entry.rcsb_entry_container_identifiers?.polymer_entity_ids||[];
    const entities=await Promise.all(ids.map(async id=>{
      try{
        const response=await fetch(base+'polymer_entity/'+encodeURIComponent(data.pdb)+'/'+encodeURIComponent(id));
        return response.ok?await response.json():null;
      }catch(e){return null;}
    }));
    for(const entity of entities){
      if(!entity)continue;
      const polymer=entity.entity_poly||{};
      const chains=String(polymer.pdbx_strand_id||'').split(',').map(c=>c.trim()).filter(Boolean);
      const type=polymer.rcsb_entity_polymer_type||polymer.type||'';
      const molecule=entity.rcsb_polymer_entity?.pdbx_description||'';
      for(const chain of chains)chainMetadata.set(chain,{rna_type:type,molecule});
    }
    drawResidueLabels();viewer.render();
  }catch(e){/* Metadata may be unavailable for older entries. */}
}
async function loadCoordinates(){
  // Large RNA structures (especially ribosomes) often have no legacy .pdb file.
  // RCSB mmCIF is the primary archive format and supports these structures.
  const base='https://files.rcsb.org/download/'+encodeURIComponent(data.pdb);
  const errors=[];
  for(const format of ['cif','pdb']){
    try{
      const response=await fetch(base+'.'+format);
      if(!response.ok)throw Error(format.toUpperCase()+' HTTP '+response.status);
      const text=await response.text();
      const candidate=viewer.addModel(text,format);
      if(!candidate.selectedAtoms({}).length){
        viewer.removeModel(candidate);
        throw Error(format.toUpperCase()+' contained no readable atoms');
      }
      model=candidate;
      loadChainMetadata();
      viewer.setClickable({},true,handlePick);
      styleModel();
      const selected=data.residues.map(r=>atoms(r).length);
      if(selected.some(n=>n===0)){
        status.textContent='Structure loaded, but selected residue(s) were not found. '
          +'Check chain IDs and residue numbering ('+selected.join(', ')+').';
      }else{
        viewer.zoomTo({or:data.residues.map(sel)});
        drawBonds(true);
      }
      if(data.settings&&Array.isArray(data.settings.view))viewer.setView(data.settings.view);
      viewer.render();
      return;
    }catch(error){errors.push(error.message);}
  }
  status.textContent='Unable to load coordinates for '+data.pdb+': '+errors.join('; ');
}
loadCoordinates();
['hb','labels','bondColor'].forEach(id=>document.getElementById(id).addEventListener('change',()=>drawBonds()));
document.getElementById('viewerBackground').addEventListener('change',setViewerBackground);
['style','color','context'].forEach(id=>document.getElementById(id).addEventListener('change',styleModel));
document.getElementById('radius').addEventListener('change',styleModel);
document.querySelectorAll('#labelChoices input').forEach(el=>el.addEventListener('change',()=>{drawResidueLabels();viewer.render();}));
document.getElementById('reset').onclick=()=>{measurementDefinition=null;document.getElementById('saveMeasure').disabled=true;
  clearMeasurements();status.textContent='Selections reset.';viewer.render();};
document.getElementById('export').onclick=()=>{
  if(!model||!visibleAtoms.length){status.textContent='No visible atoms to export.';return;}
  const format=document.getElementById('exportFormat').value;
  try{
    saveText(format==='pdb'?pdbExport(visibleAtoms):cifExport(visibleAtoms),format);
    status.textContent='Exported '+visibleAtoms.length+' visible atoms.';
  }catch(err){status.textContent='Export failed: '+err.message;}
};
mode.addEventListener('change',()=>{clearPickShapes();measurementDefinition=null;document.getElementById('saveMeasure').disabled=true;viewer.render();});
document.getElementById('png').onclick=()=>{
  const link=document.createElement('a');link.href=viewer.pngURI();
  link.download=data.pdb+'_basepair.png';link.click();};

function measurementLabel(def){
  return def.type+' ('+def.atoms.map(a=>(a.role===undefined?'context':'res'+(a.role+1))+'.'+a.atom).join('–')+')';
}
function renderMeasurementList(){
  const area=document.getElementById('measurementList');
  area.replaceChildren();
  if(!savedMeasurements.length)area.textContent='No measurements saved. Pick atoms, then click Add current measurement.';
  savedMeasurements.forEach((def,i)=>{
    const line=document.createElement('div');line.style.cssText='margin:5px 0;display:flex;gap:10px;align-items:center';
    const name=document.createElement('input');name.value=def.name;name.title='Rename measurement';name.style.width='170px';
    name.onchange=()=>{def.name=name.value.trim()||'Measurement '+(i+1);name.value=def.name;};
    const info=document.createElement('span');info.textContent=measurementLabel(def);
    const remove=document.createElement('button');remove.textContent='Remove';remove.onclick=()=>{savedMeasurements.splice(i,1);renderMeasurementList();};
    line.append(name,info,remove);area.append(line);
  });
  document.getElementById('batchMeasure').disabled=!savedMeasurements.length||!(data.batch||[]).length;
}
document.getElementById('saveMeasure').onclick=()=>{
  if(!measurementDefinition)return;
  savedMeasurements.push({type:measurementDefinition.type,atoms:measurementDefinition.atoms.map(a=>({...a})),
    name:'Measurement '+(savedMeasurements.length+1)});
  renderMeasurementList();
};
document.getElementById('clearMeasures').onclick=()=>{savedMeasurements=[];renderMeasurementList();};
document.getElementById('exportMeasures').onclick=()=>{
  if(!savedMeasurements.length)return;
  downloadBlob(new Blob([JSON.stringify({version:1,measurements:savedMeasurements},null,2)],{type:'application/json'}),'basepair_measurement_list.json');
};
document.getElementById('importMeasures').onchange=async e=>{
  const file=e.target.files[0];if(!file)return;
  try{
    const obj=JSON.parse(await file.text());
    if(!Array.isArray(obj.measurements)||obj.measurements.length>100)throw Error('Invalid list');
    for(const def of obj.measurements){
      if(!['distance','angle','dihedral'].includes(def.type))throw Error('Invalid measurement type');
      const n=def.type==='distance'?2:def.type==='angle'?3:4;
      if(!Array.isArray(def.atoms)||def.atoms.length!==n)throw Error('Invalid atom count');
      for(const a of def.atoms){
        if(!a||typeof a.atom!=='string'||a.atom.length>12||(![0,1].includes(a.role)&&a.role!==undefined))
          throw Error('Invalid atom mapping');
      }
    }
    savedMeasurements=obj.measurements.map((d,i)=>({type:d.type,atoms:d.atoms,
      name:String(d.name||'Measurement '+(i+1)).slice(0,100)}));
    renderMeasurementList();
  }catch(err){batchMessage('Cannot import measurement list: '+err.message);}
  e.target.value='';
};
const batch=(data.batch||[]);
document.getElementById('batchCount').textContent=batch.length;
let stopBatch=false;
function batchMessage(msg){document.getElementById('batchProgress').textContent=msg;}
function downloadBlob(blob,name){
  const url=URL.createObjectURL(blob),a=document.createElement('a');
  a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),30000);
}
function safeName(row,i){
  const raw=row.pdb+'_'+row.residues.map(r=>r.chain+'-'+r.resi+(r.icode||'')).join('_')+'_'+(i+1);
  return raw.replace(/[^A-Za-z0-9_.-]/g,'_').slice(0,150);
}
function rowAtoms(m,r){return m.selectedAtoms(sel(r));}
function clippedAtoms(m,row,context,radius){
  const centers=row.residues.flatMap(r=>rowAtoms(m,r));
  if(!centers.length)return [];
  if(context==='pair')return centers;
  const centerIds=new Set(centers.map(a=>a.index)),cutoff2=radius*radius;
  const all=m.selectedAtoms({});
  const near=all.filter(a=>!centerIds.has(a.index)&&centers.some(c=>{
    const dx=a.x-c.x,dy=a.y-c.y,dz=a.z-c.z;
    return dx*dx+dy*dy+dz*dz<=cutoff2;
  }));
  let extra=near;
  if(context==='residues'){
    const keys=new Set(near.map(a=>JSON.stringify([a.chain,a.resi,a.icode||'',a.model||0])));
    extra=all.filter(a=>!centerIds.has(a.index)&&keys.has(JSON.stringify([a.chain,a.resi,a.icode||'',a.model||0])));
  }
  return [...new Map([...centers,...extra].map(a=>[a.index,a])).values()];
}
function correspondingAtoms(m,row,definition){
  return definition.atoms.map(item=>{
    const residue=item.role!==undefined?row.residues[item.role]:item;
    return rowAtoms(m,residue).find(a=>a.atom===item.atom);
  });
}
function csvQuote(v){return '"'+String(v===undefined||v===null?'':v).replace(/"/g,'""')+'"';}
function measurementCsv(){
  const identity=['PDB_ID','chain1','resi1','icode1','chain2','resi2','icode2'];
  const names=savedMeasurements.map((d,i)=>'M'+(i+1)+'_'+d.name.replace(/[^A-Za-z0-9_-]/g,'_'));
  const cols=[...identity,...names,...names.map(n=>n+'_status')];
  const grouped=new Map();
  for(const result of batchResults){
    const key=result.rowIndex;
    if(!grouped.has(key))grouped.set(key,{...result});
    const item=grouped.get(key);
    item[names[result.measureIndex]]=result.value;
    item[names[result.measureIndex]+'_status']=result.status;
  }
  return [cols.map(csvQuote).join(','),...grouped.values().map(row=>cols.map(k=>csvQuote(row[k])).join(','))].join('\\n')+'\\n';
}
function showDistribution(){
  const container=document.getElementById('batchChart');container.replaceChildren();
  if(!batchResults.length){container.textContent='No measurements available.';return;}
  const selector=document.createElement('select');
  savedMeasurements.forEach((def,i)=>{const opt=document.createElement('option');opt.value=i;opt.textContent=def.name+' — '+measurementLabel(def);selector.append(opt);});
  container.append(selector);
  const plot=document.createElement('div');container.append(plot);
  function draw(){
    plot.replaceChildren();
    const values=batchResults.filter(r=>r.measureIndex===Number(selector.value)).map(r=>r.value).filter(v=>typeof v==='number'&&Number.isFinite(v));
    if(!values.length){plot.textContent='No valid measurements to plot.';return;}
    const min=Math.min(...values),max=Math.max(...values),bins=20;
    const counts=Array(bins).fill(0),width=max-min||1;
    for(const value of values)counts[Math.min(bins-1,Math.floor((value-min)/width*bins))]++;
    const highest=Math.max(...counts);
    const heading=document.createElement('div');
    heading.textContent='Distribution: '+values.length+' valid / '+batch.length+' observations. Range: '+min.toFixed(2)+' to '+max.toFixed(2);
    plot.append(heading);
    const chart=document.createElement('div');
    chart.style.cssText='display:flex;align-items:flex-end;gap:2px;height:105px;max-width:620px;margin:10px 0';
    for(let i=0;i<bins;i++){
      const bar=document.createElement('div');
      bar.style.cssText='flex:1;background:#58a6ff;min-height:1px;height:'+Math.max(1,counts[i]/highest*100)+'%';
      bar.title=(min+i*width/bins).toFixed(2)+'–'+(min+(i+1)*width/bins).toFixed(2)+': '+counts[i];
      chart.append(bar);
    }
    plot.append(chart);
  }
  selector.onchange=draw;draw();
}
async function runBatch(kind){
  if(batchBusy||!batch.length)return;
  if(kind==='measure'&&!savedMeasurements.length){batchMessage('Add at least one measurement first.');return;}
  if(kind==='clips'&&typeof JSZip==='undefined'){batchMessage('ZIP library unavailable. Please retry.');return;}
  batchBusy=true;stopBatch=false;
  document.getElementById('batchClips').disabled=true;
  document.getElementById('batchMeasure').disabled=true;
  document.getElementById('batchCsv').style.display='none';
  document.getElementById('batchChart').replaceChildren();
  const context=document.getElementById('context').value;
  const radius=Math.min(50,Math.max(0.5,Number(document.getElementById('radius').value)||5));
  const format=document.getElementById('batchFormat').value;
  const definitions=savedMeasurements.map(d=>({...d,atoms:d.atoms.map(a=>({...a}))}));
  const zip=kind==='clips'?new JSZip():null;
  const errors=[],cache=new Map();
  batchResults=[];
  // Work sequentially and remove each temporary model to limit browser memory.
  try{
    for(let i=0;i<batch.length;i++){
      const row=batch[i];
      batchMessage('Processing '+(i+1)+' / '+batch.length+' ('+row.pdb+'); failures: '+errors.length);
      await new Promise(resolve=>setTimeout(resolve,0));
      let temporary=null;
      try{
        let entry=cache.get(row.pdb);
        if(!entry){
          const base='https://files.rcsb.org/download/'+encodeURIComponent(row.pdb);
          let lastError='';
          for(const formatName of ['cif','pdb']){
            try{
              const response=await fetch(base+'.'+formatName);
              if(!response.ok)throw Error('HTTP '+response.status);
              entry={text:await response.text(),format:formatName};
              break;
            }catch(e){lastError=e.message;}
          }
          if(!entry)throw Error('Coordinates unavailable: '+lastError);
          cache.set(row.pdb,entry);
          // Avoid retaining hundreds of full ribosome structures in memory.
          if(cache.size>2)cache.delete(cache.keys().next().value);
        }
        temporary=viewer.addModel(entry.text,entry.format);
        if(kind==='clips'){
          const selected=clippedAtoms(temporary,row,context,radius);
          if(!selected.length)throw Error('Base-pair residues not found');
          const output=format==='pdb'?pdbExport(selected):cifExport(selected);
          zip.file(safeName(row,i)+'.'+format,output);
        }else{
          const r1=row.residues[0],r2=row.residues[1];
          definitions.forEach((definition,j)=>{
            const selected=correspondingAtoms(temporary,row,definition);
            const valid=selected.every(Boolean);
            const value=valid?measure(definition.type,selected):NaN;
            batchResults.push({rowIndex:i,measureIndex:j,
              PDB_ID:row.pdb,chain1:r1.chain,resi1:r1.resi,icode1:r1.icode||'',
              chain2:r2.chain,resi2:r2.resi,icode2:r2.icode||'',
              value:Number.isFinite(value)?Number(value.toFixed(5)):'',
              status:!valid?'missing atom':Number.isFinite(value)?'ok':'undefined geometry'});
          });
        }
      }catch(err){
        errors.push(safeName(row,i)+': '+err.message);
        if(kind==='measure'){
          const r1=row.residues[0],r2=row.residues[1];
          definitions.forEach((definition,j)=>batchResults.push({rowIndex:i,measureIndex:j,
            PDB_ID:row.pdb,chain1:r1.chain,resi1:r1.resi,icode1:r1.icode||'',
            chain2:r2.chain,resi2:r2.resi,icode2:r2.icode||'',
            value:'',status:err.message}));
        }
      }finally{
        if(temporary)viewer.removeModel(temporary);
      }
    }
    if(kind==='clips'){
      if(errors.length)zip.file('failed_observations.txt',errors.join('\\n')+'\\n');
      batchMessage('Packaging '+(batch.length-errors.length)+' structures as ZIP…');
      const blob=await zip.generateAsync({type:'blob',compression:'DEFLATE',compressionOptions:{level:1}},
        progress=>batchMessage('Packaging ZIP: '+progress.percent.toFixed(0)+'%'));
      downloadBlob(blob,'basepair_clips_'+context+'_'+radius+'A.zip');
      batchMessage('Downloaded '+(batch.length-errors.length)+' clipped structures. '+errors.length+' failures (listed in ZIP).');
    }else{
      showDistribution();
      document.getElementById('batchCsv').style.display='inline-block';
      batchMessage('Calculated '+batchResults.filter(r=>r.status==='ok').length+' / '+batchResults.length+' measurements across '+batch.length+' observations. Download CSV for all values and statuses.');
    }
  }catch(e){batchMessage('Batch failed: '+e.message);}
  finally{
    batchBusy=false;
    document.getElementById('batchClips').disabled=false;
    document.getElementById('batchMeasure').disabled=!savedMeasurements.length;
    viewer.render();
  }
}
document.getElementById('batchClips').onclick=()=>runBatch('clips');
document.getElementById('batchMeasure').onclick=()=>runBatch('measure');
document.getElementById('batchCsv').onclick=()=>downloadBlob(new Blob([measurementCsv()],{type:'text/csv'}),'basepair_measurements.csv');
renderMeasurementList();

document.getElementById('share').onclick=async()=>{
  const origin=document.referrer||window.location.href;
  const url=new URL(origin);
  const snapshot={...data,batch:[],settings:{color:document.getElementById('color').value,
    bondColor:document.getElementById('bondColor').value,
    style:document.getElementById('style').value,
    background:document.getElementById('viewerBackground').value,
    hb:document.getElementById('hb').checked,
    labels:document.getElementById('labels').checked,
    context:document.getElementById('context').value,
    radius:Number(document.getElementById('radius').value),
    resLabels:labelFields(),
    view:viewer.getView()}};
  url.searchParams.set('bp_view',JSON.stringify(snapshot));
  try{await navigator.clipboard.writeText(url.href);status.textContent='Share link copied.';}
  catch(err){status.textContent='Clipboard unavailable. Share URL: '+url.href;}
};
</script></body></html>
""".replace("__DATA__", safe)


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

TITLE_HTML = '<div class="app-title">RNA Base Pair Explorer</div>'

# Open a shared base-pair view without repeating the original search.
shared_view = st.query_params.get("bp_view")
if shared_view:
    try:
        shared = json.loads(shared_view)
        if not isinstance(shared, dict) or not re.fullmatch(r"[A-Za-z0-9]{4}", str(shared.get("pdb", ""))):
            raise ValueError("Invalid PDB identifier")
        residues = shared.get("residues")
        if not isinstance(residues, list) or len(residues) != 2:
            raise ValueError("Invalid residue selection")
        for residue_item in residues:
            if not isinstance(residue_item, dict):
                raise ValueError("Invalid residue data")
            residue_item["resi"] = int(residue_item["resi"])
            residue_item["chain"] = str(residue_item["chain"])[:12]
            residue_item["icode"] = str(residue_item.get("icode", ""))[:4]
            residue_item["base"] = str(residue_item.get("base", ""))[:4]
        bonds = shared.get("bonds", [])
        if not isinstance(bonds, list) or len(bonds) > 7:
            raise ValueError("Invalid hydrogen-bond list")
        for bond in bonds:
            if not isinstance(bond, dict) or not isinstance(bond.get("atoms"), list) or len(bond["atoms"]) != 2:
                raise ValueError("Invalid hydrogen-bond atom pair")
            bond["atoms"] = [str(atom)[:8] for atom in bond["atoms"]]
        shared["bonds"] = bonds
        st.markdown(TITLE_HTML, unsafe_allow_html=True)
        st.markdown('<div class="header-divider" aria-hidden="true"></div>', unsafe_allow_html=True)
        st.subheader("Shared RNA base-pair visualization")
        st.components.v1.html(molecular_viewer_html(shared), height=900, scrolling=True)
        st.stop()
    except (ValueError, TypeError, KeyError, json.JSONDecodeError) as exc:
        st.warning(f"Invalid shared visualization: {exc}")

# ==================================================
# Google Drive data loading
# ==================================================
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
if "overview_epoch" not in st.session_state:
    st.session_state.overview_epoch = 0

def ensure_download(file_id, path):
    if Path(path).is_file() and Path(path).stat().st_size > 0:
        return
    temp = path + ".partial"
    try:
        gdown.download(id=file_id, output=temp, quiet=True)
        if not Path(temp).exists():
            raise RuntimeError(f"Google Drive download failed: {path}")
        with duckdb.connect() as db:
            db.execute("SELECT * FROM read_parquet(?) LIMIT 1", [temp])
        Path(temp).replace(path)
    finally:
        Path(temp).unlink(missing_ok=True)

# Serialize initial downloads across concurrent visitors. The prepared Parquet
# files remain on the server, so subsequent sessions only check their presence.
@st.cache_resource(show_spinner=False)
def database_download_lock():
    return Lock()


def prepare_database():
    with database_download_lock():
        ensure_download(BP_ID, BP_FILE)
        ensure_download(META_ID, META_FILE)


# Equal outer columns preserve the title's center independently of the guide.
with st.container(key="home_header"):
    _, title_col, guide_col = st.columns([1, 3, 1], gap="small", vertical_alignment="center")
    with title_col:
        st.markdown(TITLE_HTML, unsafe_allow_html=True)
    with guide_col, st.container(key="home_guide"):
        with st.popover("How to use"):
            st.markdown(
                """
            **1. Search for base pairs.** The database loads automatically. Choose a
            nucleotide pair (such as G–U) or **All**. In **Natural language**, describe
            hydrogen bonds or interacting RNA molecules—for example,
            *find base pairs between tRNA and mRNA*. You can also enter hydrogen bonds
            directly in **Manual list** mode. Click **Search**.
        
            You can also click a cell in the **Database overview** heatmap to find
            the observations for that ordered nucleotide pair and LW family.

            **2. Narrow your results.** Open **Filter results** to refine matches by
            molecule identity, organism, experimental method, resolution, or other
            available fields. The results table shows up to 1,000 matching observations.
        
            **3. Explore a structure.** Click a row in the results table to open its
            interactive 3D view. Choose **Base pair only**, **Nearby atoms**, or
            **Nearby residues**, and set the distance cutoff in ångströms (Å).
            Use **Residue labels** to show residue and molecule information.
        
            **4. Measure and compare.** Select **Distance**, **Angle**, or **Dihedral**
            in the viewer, then click 2, 3, or 4 atoms, respectively. Click
            **Add current measurement** to save it. Repeat as needed, then select
            **Calculate saved measurements for all** to analyze the displayed matches.
        
            **5. Download your results.** Export the visible clipped structure as PDB
            or mmCIF, download clipped structures for the displayed matches as a ZIP,
            or download the batch measurements as CSV. You can also export a measurement
            list as JSON to reuse later.
        
            **Appearance.** Use the upper-right app menu (⋮) to choose Light, Dark, or System.

            *Tip: Batch operations use the displayed matches and can take longer for
            large structures. Start with a small result set when trying them out.*
                """
            )

st.markdown('<div class="header-divider" aria-hidden="true"></div>', unsafe_allow_html=True)

# ==================================================
# STEP 5 — Safe zone
# ==================================================
def dataset_signature(path):
    info = Path(path).stat()
    return (info.st_size, info.st_mtime_ns)


@st.cache_data(show_spinner=False, max_entries=4)
def database_basics(bp_file, signature):
    with duckdb.connect() as db:
        counts = db.execute(
            "SELECT COUNT(*), COUNT(DISTINCT PDB_ID) FROM read_parquet(?)", [bp_file]
        ).fetchone()
        options = ["All"] + [r[0] for r in db.execute(
            "SELECT DISTINCT base_pair FROM read_parquet(?) ORDER BY base_pair", [bp_file]
        ).fetchall()]
    return counts[0], counts[1], options


@st.cache_data(show_spinner=False, max_entries=4)
def cached_overview(bp_file, meta_file, bp_signature, meta_signature):
    return load_overview(bp_file, meta_file)


@st.cache_data(show_spinner=False, max_entries=12)
def cached_heatmap_png(data, show_counts, palette):
    return heatmap_png(data, show_counts, palette)


try:
    with st.spinner("Preparing RNA base-pair database… The first visit after a server restart may take longer."):
        prepare_database()
        bp_signature = dataset_signature(BP_FILE)
        bp_count, pdb_count, bp_options = database_basics(BP_FILE, bp_signature)
except Exception as exc:
    st.error(f"Unable to prepare database: {exc}")
    st.button("Retry database loading", key="retry_database_loading")
    st.stop()

st.markdown(
    f"""
    <div class="database-metrics" aria-label="Database summary">
        <div class="database-stat">
            <div class="database-stat-value">{bp_count:,}</div>
            <div class="database-stat-label">Base-pair observations</div>
        </div>
        <div class="database-stat">
            <div class="database-stat-value">{pdb_count:,}</div>
            <div class="database-stat-label">Unique structures</div>
        </div>
    </div>
    """,
    unsafe_allow_html=True
)

# Database-wide summary is independent of the current query and filters.
overview_cell = None
with st.container(key="database_overview"), st.expander("Database overview", expanded=True):
    try:
        with st.spinner("Summarizing database..."):
            methods, heatmap = cached_overview(BP_FILE, META_FILE, bp_signature,
                                               dataset_signature(META_FILE))
        with st.container(border=True, key="overview_method_panel"):
            st.markdown("#### Experimental method distribution")
            label_color = "#26384a" if getattr(getattr(st.context, "theme", None), "type", None) == "light" else "#F1F5F9"
            st.markdown('<div class="overview-method-hint">Swipe or scroll horizontally to see the full chart.</div>', unsafe_allow_html=True)
            with st.container(key="overview_method_scroll"):
                st.altair_chart(method_chart(methods, label_color), width="stretch", height=340)
            st.caption("Each unique PDB structure is counted once. EM includes entries reported "
                       "as electron microscopy; structures with different recorded methods are grouped as Multiple methods.")

        with st.container(border=True, key="overview_geometry_panel"):
            st.markdown("#### Base-pair distribution by Leontis–Westhof family")
            st.caption("Click or tap a cell to search its ordered nucleotide combination and LW family. "
                       "Hover over a cell or turn on cell counts to see exact numbers. "
                       "This starts a new search, independent of the form below.")
            st.caption(f"Geometry classification: [Leontis & Westhof (2001), original paper]({LW_REFERENCE}).")
            view_col, theme_col = st.columns(2)
            with view_col:
                overview_view = st.radio("Display", ["Heatmap", "Table"], horizontal=True,
                                         key="overview_view")
            with theme_col:
                palette = st.selectbox("Heatmap color theme", list(PALETTES),
                                       index=list(PALETTES).index(DEFAULT_PALETTE),
                                       key="overview_palette")
            show_counts = st.toggle("Show heatmap cell counts", value=False, key="overview_show_counts")
            matrix = heatmap_table(heatmap)
            png_col, csv_col = st.columns(2)
            with png_col:
                try:
                    st.download_button("Download heatmap (PNG)",
                                       data=cached_heatmap_png(heatmap, show_counts, palette),
                                       file_name="rna_base_pair_heatmap.png", mime="image/png",
                                       key="overview_png", on_click="ignore")
                except Exception as exc:
                    # Image export should not prevent database searches.
                    st.caption(f"PNG export unavailable: {exc}")
            with csv_col:
                st.download_button("Download table (CSV)", data=matrix.to_csv(),
                                   file_name="rna_base_pair_distribution.csv", mime="text/csv",
                                   key="overview_csv", on_click="ignore")
            st.markdown('<div class="overview-scroll-hint">Swipe or scroll horizontally to see all 16 base-pair columns.</div>',
                        unsafe_allow_html=True)
            if overview_view == "Heatmap":
                with st.container(key="overview_heatmap_scroll"):
                    event = st.altair_chart(
                        heatmap_chart(heatmap, show_counts, palette), width="stretch", height=560,
                        key=f"database_heatmap_{st.session_state.overview_epoch}_{int(show_counts)}_{palette}",
                        on_select="rerun", selection_mode="heatmap_cell",
                    )
                overview_cell = selected_cell(event)
            else:
                st.dataframe(matrix.reset_index(), width="stretch", height=505,
                             hide_index=True, key="overview_count_table",
                             column_config={"Leontis–Westhof family": st.column_config.TextColumn(
                                 "Leontis–Westhof family", pinned=True)})
                st.caption("Switch to Heatmap to select a base-pair family for searching.")
            applied = st.session_state.get("query_criteria") or {}
            if applied.get("overview_pair") and applied.get("overview_lw"):
                with st.container(key="overview_selection_message"):
                    st.info(f"Selected {applied['overview_pair']} / {applied['overview_lw']}. "
                            "Matching results are displayed below Search criteria.")
            covered = int(heatmap["observations"].sum())
            with st.container(key="overview_summary"):
                st.caption(f"{covered:,} observations of ordered A/C/G/U pairs are included. "
                           f"{bp_count - covered:,} observations involving other residue identities are outside this grid. "
                           "Reversed mixed-edge symbols (e.g., cHW and cWH) share a family; "
                           "LW values outside the 12 families are Unidentified.")
    except Exception as exc:
        st.warning(f"Database overview unavailable: {exc}")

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
# User inputs — a single, clearly defined search criteria panel.
# ==================================================
with st.container(border=True, key="search_criteria_panel"):
    st.markdown("### 🔍 Search criteria")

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
            "Describe hydrogen bonds, RNA molecule identities, or other conditions",
            placeholder=(
                "Example: find all base pairs between tRNA and mRNA; "
                "or standard Watson–Crick G-C hydrogen bonds"
            ),
            key="hbond_description",
            height=160
        )
        manual_hbonds_input = ""
    else:
        manual_hbonds_input = st.text_input(
            "Hydrogen bonds (comma-separated)",
            placeholder="e.g. G.O6-C.N4, G.N1-C.N3, G.N2-C.O2",
            key="hbonds_input"
        )
        hbond_description = ""

    search_clicked = st.button("🔍 Search", key="search_button")


# ==================================================
# Run search
# ==================================================
if search_clicked or overview_cell is not None:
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

    if overview_cell is not None:
        pair, family = overview_cell
        st.session_state.search_bp = pair
        st.session_state.query_criteria = {"overview_pair": pair, "overview_lw": family}
        st.session_state.search_summary = f"Base pair (ordered): {pair} | LW family: {family}"
        with st.spinner("Searching selected heatmap cell..."):
            try:
                st.session_state.results, st.session_state.result_count = search_pairs(pair, [])
            except Exception as exc:
                st.session_state.search_error = str(exc)
        # A fresh chart key clears its read-only selection state, allowing
        # the same cell to be selected again after a subsequent manual search.
        st.session_state.overview_epoch += 1
        st.rerun()
    elif input_mode == "Natural language":
        if not hbond_description.strip():
            # Blank description adds no conditions; "All" searches every pair type.
            st.session_state.search_summary = search_summary(bp, [], {})
            with st.spinner("Searching base-pair database..."):
                try:
                    st.session_state.results, st.session_state.result_count = search_pairs(bp, [])
                except Exception as exc:
                    st.session_state.search_error = str(exc)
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
if st.session_state.results is not None:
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
def style_result_rows(frame, selected_rows=()):
    """Use translucent colors so table banding works in both native themes."""
    style = frame.style
    alternating = frame.index[1::2]
    if len(alternating):
        style = style.set_properties(
            subset=pd.IndexSlice[alternating, :],
            **{"background-color": "rgba(100, 116, 139, 0.10)"})
    selected = [row for row in selected_rows if isinstance(row, (int, np.integer))
                and 0 <= row < len(frame)]
    if selected:
        style = style.set_properties(
            subset=pd.IndexSlice[selected, :],
            **{"background-color": "rgba(13, 148, 136, 0.24)"})
    return style


results = st.session_state.results

if results is not None:
    st.markdown(f"### Results ({st.session_state.result_count:,} matches)")

    if results.empty:
        st.info("No matching base pairs found.")
    else:
        # Select a base-pair instance directly from the search results table.
        # PDB_ID is displayed first to make the row easy to select.
        display_columns = ["PDB_ID"] + [c for c in results.columns if c != "PDB_ID"]
        table_key = f"bp_results_table_{st.session_state.filter_serial}_{hash(str(active_filters))}"
        prior_selection = st.session_state.get(table_key, {}).get("selection", {}).get("rows", [])
        display_frame = results[display_columns].reset_index(drop=True)
        table_event = st.dataframe(
            style_result_rows(display_frame, prior_selection),
            width="stretch",
            hide_index=True,
            on_select="rerun",
            selection_mode="single-row",
            key=table_key,
        )

        try:
            show_distance_kde(st.session_state.search_bp, st.session_state.parsed_hbonds, active_filters)
        except Exception as exc:
            st.warning(f"Distance distribution unavailable: {exc}")

        selected_rows = [row for row in table_event.selection.rows if 0 <= row < len(results)]
        if selected_rows:
            row = results.iloc[selected_rows[0]]
            st.subheader("Interactive 3D base-pair view")
            st.caption(f"Selected base pair: {row['base_pair']} · PDB {row['PDB_ID']} · "
                       f"{row['chain_ID_res1']}:{row['res_index_res1']} / "
                       f"{row['chain_ID_res2']}:{row['res_index_res2']}")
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
                row=row,
                batch_rows=[
                    {"pdb": str(r["PDB_ID"]).strip().upper(),
                     "residues": [
                         {"chain": str(r[f"chain_ID_res{i}"]).strip(),
                          "resi": int(float(r[f"res_index_res{i}"])),
                          "icode": "" if pd.isna(r.get(f"icode_res{i}")) else str(r.get(f"icode_res{i}")).strip()}
                         for i in (1, 2)]}
                    for _, r in results.iterrows()
                    if pd.notna(r.get("PDB_ID"))
                    and all(pd.notna(r.get(f"res_index_res{i}")) for i in (1, 2))
                ],
            )

        st.caption(f"Showing {len(results):,} of {st.session_state.result_count:,} matches; download includes displayed matches.")

        st.download_button(
            label="Download displayed results as CSV",
            data=results.to_csv(index=False),
            file_name="bp_search_results.csv",
            mime="text/csv"
        )
