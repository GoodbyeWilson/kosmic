"""
Enrichr Provider
=================
Fetch gene set libraries from Enrichr (Ma'ayan Lab).
No authentication required. Returns {pathway_name: [gene_list]}.

API: https://maayanlab.cloud/Enrichr/
Pure Python — no GUI imports.
"""

import urllib.request

BASE_URL = "https://maayanlab.cloud/Enrichr"

def fetch_library(library_name, timeout=60):
    """Download a complete gene set library from Enrichr.

    Parameters
    ----------
    library_name : str
        Exact library name (e.g. 'KEGG_2026', 'MSigDB_Hallmark_2020').
    timeout : int
        Request timeout in seconds.

    Returns
    -------
    dict
        {pathway_name: [gene_list]}.

    Raises
    ------
    urllib.error.URLError
        If the request fails.
    ValueError
        If the response is empty or unparseable.
    """
    return parse_library_text(fetch_library_text(library_name, timeout))


def library_url(library_name):
    """The Enrichr address a library is downloaded from."""
    return f"{BASE_URL}/geneSetLibrary?mode=text&libraryName={library_name}"


def fetch_library_text(library_name, timeout=60):
    """Download a library from Enrichr as the text Enrichr serves.

    Kept separate from the parsing so a caller can fingerprint exactly
    what was downloaded (see kosmic.reference.pathways.libraries).
    """
    req = urllib.request.Request(library_url(library_name))
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        text = resp.read().decode("utf-8")
    if not text.strip():
        raise ValueError(f"Empty response for library '{library_name}'")
    return text


def parse_library_text(text):
    """Parse Enrichr's library text into {pathway_name: [gene_list]}."""
    pathways = {}
    for line in text.strip().split("\n"):
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        name = parts[0].strip()
        # parts[1] is often empty or a description
        genes = [g.strip() for g in parts[2:] if g.strip()]
        if name and genes:
            pathways[name] = genes

    return pathways
