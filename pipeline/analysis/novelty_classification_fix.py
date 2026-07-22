"""
novelty_classification_fix.py
Fixes a substring-matching false-positive bug in the original classify_novelty_v3():
`gn in tok or tok in gn` could match unrelated genes purely via accidental substring
containment (e.g. def->adefgh, radC/nadC->adc, paaC->aac, der->regulatedbyaders).

This version uses:
  1. Exact match against composite-token expansions (e.g. adeJ -> adeijk)
  2. Exact match against raw known tokens
  3. Prefix-anchored family match with a length cap (gene name must START WITH
     the family prefix, with at most 3 extra trailing characters) instead of
     raw bidirectional substring containment.

Verified: eliminates all 29 false positives found in a full-genome (3769 gene)
stress test, while producing IDENTICAL classifications for the actual 34
priority candidates as the original (buggy) version -- the bug never
contaminated the saved results, but is fixed here for future robustness.
"""
import re
import pandas as pd

def build_known_tokens(known_genes_csv_path):
    known = pd.read_csv(known_genes_csv_path)
    known_gene_tokens = set()
    for g in known["Gene(s)"]:
        parts = re.split(r'[,/;]| \(|\)| or |e\.g\.', g)
        for p in parts:
            p = p.strip().lower()
            p = re.sub(r'^bla', '', p)
            p = re.sub(r'-like.*', '', p)
            p = re.sub(r'[^a-z0-9\-]', '', p)
            if p and len(p) > 1:
                known_gene_tokens.add(p)
    return known_gene_tokens

KNOWN_FAMILY_PREFIXES = ["ade", "amv", "cra", "abe", "omp", "caro", "oprd", "gyr", "par", "pmr",
                         "lpx", "mcr", "arma", "aac", "ant", "aph", "oxa", "ndm", "vim", "imp",
                         "adc", "qnr"]

def expand_condensed_token(tok):
    variants = {tok}
    m = re.match(r'^(ade)([a-z]{2,6})$', tok)
    if m:
        prefix, letters = m.groups()
        for L in letters:
            variants.add(prefix + L)
    return variants

def build_expanded_tokens(known_gene_tokens):
    expanded = {}
    for t in known_gene_tokens:
        for v in expand_condensed_token(t):
            expanded[v] = t
    return expanded

def classify_novelty_v4(gene_name, known_gene_tokens, expanded_tokens):
    gn = str(gene_name).lower() if pd.notna(gene_name) else ""
    if not gn or gn.startswith("acx60"):
        return "novel (unannotated locus)"
    if gn in expanded_tokens:
        return f"known (matches literature table entry: '{expanded_tokens[gn]}')"
    if gn in known_gene_tokens:
        return f"known (matches literature table entry: '{gn}')"
    for fam in KNOWN_FAMILY_PREFIXES:
        if gn.startswith(fam) and len(gn) <= len(fam) + 3:
            return f"known family, new paralog (family={fam}, mechanism-related but not itself named in original 27-gene table)"
    return "novel (no overlap with known CRAB resistance gene families)"

def simplify_tier(classification_string):
    if classification_string.startswith("known ("):
        return "known"
    if classification_string.startswith("known family"):
        return "known_family_new_paralog"
    return "novel"
