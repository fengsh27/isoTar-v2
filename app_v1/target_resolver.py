"""Resolve user-supplied target lists to RefSeq accessions.

Extracted from app.py so the logic can be tested in isolation (no Flask import).

A gene target may be given as:
  - a gene symbol (TP53), case-insensitive -> every RefSeq record of the gene;
  - an Ensembl / FlyBase / WormBase GENE id (ENSG00000141510, FBgn0004034,
    WBGene00000001) -> every RefSeq record of the gene;
  - an Ensembl / FlyBase TRANSCRIPT id (ENST00000269305, FBtr0070071), with or
    without its version -> only its exact RefSeq twin; one with no twin is
    rejected with a reason rather than widened to its gene;
  - a RefSeq accession (NM_000546) -> itself. The website no longer offers
    this, but the API keeps it for scripts and the network pairs box.
WormBase transcript names (2L52.1a.1) look like symbols, so a worm token that
is not a symbol is also tried as a transcript name.

Ensembl ids resolve through ensembl_lookup (reference_mapping.db schema >= 2,
built by reference_mapping/refresh_gene_mapping.py). On an older database they
are reported as unsupported instead of silently matching nothing.
"""

import os
import re
import sqlite3

DEFAULT_REFERENCE_DB = os.environ.get(
    "ISOTAR_REFERENCE_MAPPING_DB",
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "reference_mapping.db"),
)

# RefSeq accession shape: NM_xxx, NR_xxx, XM_xxx (optional .version)
ACCESSION_RE = re.compile(r"^[A-Z]{2,3}_\d+(\.\d+)?$")
# Gene ids: Ensembl (ENSG, ENSMUSG, ENSDARG, ...; optional .version), FlyBase,
# WormBase. Transcript ids: Ensembl (ENST, ENSMUST, ...) and FlyBase.
ENSEMBL_GENE_RE = re.compile(r"^(ENS[A-Z]*G\d+|FBGN\d+|WBGENE\d+)(\.\d+)?$", re.I)
ENSEMBL_TRANSCRIPT_RE = re.compile(r"^(ENS[A-Z]*T\d+|FBTR\d+)(\.\d+)?$", re.I)

MATCH_SYMBOL = "symbol"
MATCH_ENSEMBL_GENE = "ensembl_gene"
MATCH_ENSEMBL_TRANSCRIPT = "ensembl_transcript"
MATCH_ACCESSION = "accession"

_CHUNK = 900   # stay under SQLite's 999 bound-variable limit


def genome_to_species(genome):
    """Map a UCSC-style genome code to the species value used in gene_mapping."""
    if genome in ("hg19", "hg38"):
        return "hsa_" + genome
    return genome


def canonical_ensembl_id(token):
    """Upper/mixed case and version normalised to how ids are stored:
    ensg00000141510.18 -> ENSG00000141510, fbgn0004034 -> FBgn0004034,
    wbgene00000001 -> WBGene00000001."""
    base = token.split(".")[0]
    upper = base.upper()
    if upper.startswith("FBGN"):
        return "FBgn" + base[4:]
    if upper.startswith("FBTR"):
        return "FBtr" + base[4:]
    if upper.startswith("WBGENE"):
        return "WBGene" + base[6:]
    return upper


def classify(token):
    """'accession' | 'ensembl_gene' | 'ensembl_transcript' | 'symbol'."""
    if ACCESSION_RE.match(token):
        return MATCH_ACCESSION
    if ENSEMBL_GENE_RE.match(token):
        return MATCH_ENSEMBL_GENE
    if ENSEMBL_TRANSCRIPT_RE.match(token):
        return MATCH_ENSEMBL_TRANSCRIPT
    return MATCH_SYMBOL


def _chunks(seq, size):
    for i in range(0, len(seq), size):
        yield seq[i:i + size]


def _has_ensembl_lookup(conn):
    try:
        row = conn.execute("SELECT value FROM mapping_source WHERE key = 'schema'").fetchone()
        return bool(row) and int(row[0]) >= 2
    except (sqlite3.OperationalError, ValueError, TypeError):
        return False


def _resolve(tokens, genome, db, check_accessions):
    """Resolve stripped, non-empty tokens for one species.

    Returns {token: {"matched_by", "refseqs" (set), "symbols" (set), "reason"}}.
    "matched_by" is None when the token resolved to nothing; "reason" says why.
    With check_accessions False, RefSeq-shaped tokens pass through unchecked
    (job submission's long-standing behaviour); with True they must exist in
    gene_mapping (validation)."""
    species = genome_to_species(genome)
    out = {}
    kinds = {}
    for t in tokens:
        kinds[t] = classify(t)
        out[t] = {"matched_by": None, "refseqs": set(), "symbols": set(), "reason": None}

    if not check_accessions:
        for t, k in kinds.items():
            if k == MATCH_ACCESSION:
                out[t].update(matched_by=MATCH_ACCESSION, refseqs={t.split(".")[0]})

    if not os.path.exists(db):
        for t, r in out.items():
            if r["matched_by"] is None:
                r["reason"] = "the reference mapping database is not available"
        return out

    conn = sqlite3.connect(db)
    try:
        # Symbols (case-insensitive). Worm tokens that are not symbols are
        # retried below as WormBase transcript names.
        by_upper = {}
        for t, k in kinds.items():
            if k == MATCH_SYMBOL:
                by_upper.setdefault(t.upper(), []).append(t)
        for chunk in _chunks(list(by_upper), _CHUNK):
            q = ",".join(["?"] * len(chunk))
            for sym, raw_id in conn.execute(
                    "SELECT symbol, raw_id FROM gene_mapping WHERE species = ? "
                    "AND symbol COLLATE NOCASE IN ({})".format(q), [species] + chunk):
                for t in by_upper.get(sym.upper(), ()):
                    out[t]["matched_by"] = MATCH_SYMBOL
                    out[t]["refseqs"].add(raw_id)
                    out[t]["symbols"].add(sym)

        # RefSeq accessions that must exist.
        if check_accessions:
            accs = {}
            for t, k in kinds.items():
                if k == MATCH_ACCESSION:
                    accs.setdefault(t.split(".")[0], []).append(t)
            for chunk in _chunks(list(accs), _CHUNK):
                q = ",".join(["?"] * len(chunk))
                for raw_id, sym in conn.execute(
                        "SELECT raw_id, symbol FROM gene_mapping WHERE species = ? "
                        "AND raw_id IN ({})".format(q), [species] + chunk):
                    for t in accs[raw_id]:
                        out[t].update(matched_by=MATCH_ACCESSION)
                        out[t]["refseqs"].add(raw_id)
                        if sym:
                            out[t]["symbols"].add(sym)

        # Ensembl / FlyBase / WormBase ids.
        ens = {}
        for t, k in kinds.items():
            if k in (MATCH_ENSEMBL_GENE, MATCH_ENSEMBL_TRANSCRIPT):
                ens.setdefault((canonical_ensembl_id(t), k), []).append(t)
            elif k == MATCH_SYMBOL and species == "cel" and out[t]["matched_by"] is None:
                ens.setdefault((t, MATCH_ENSEMBL_TRANSCRIPT), []).append(t)   # worm transcript name
        if ens and not _has_ensembl_lookup(conn):
            for toks in ens.values():
                for t in toks:
                    if out[t]["matched_by"] is None:
                        out[t]["reason"] = ("Ensembl ids are not supported by this server's reference "
                                            "mapping (ensembl_lookup missing)")
            ens = {}
        if ens:
            ids = sorted({i for i, _ in ens})
            raw_by_key = {}
            for chunk in _chunks(ids, _CHUNK):
                q = ",".join(["?"] * len(chunk))
                for ensembl_id, kind, raw_id in conn.execute(
                        "SELECT ensembl_id, kind, raw_id FROM ensembl_lookup WHERE species = ? "
                        "AND ensembl_id IN ({})".format(q), [species] + chunk):
                    match = MATCH_ENSEMBL_GENE if kind == "gene" else MATCH_ENSEMBL_TRANSCRIPT
                    raw_by_key.setdefault((ensembl_id, match), set()).add(raw_id)
            all_raw = set().union(*raw_by_key.values()) if raw_by_key else set()
            sym_of = {}
            for chunk in _chunks(sorted(all_raw), _CHUNK):
                q = ",".join(["?"] * len(chunk))
                for raw_id, sym in conn.execute(
                        "SELECT raw_id, symbol FROM gene_mapping WHERE species = ? "
                        "AND raw_id IN ({})".format(q), [species] + chunk):
                    sym_of[raw_id] = sym
            for key, toks in ens.items():
                raws = raw_by_key.get(key, set())
                for t in toks:
                    if out[t]["matched_by"] is not None:
                        continue
                    if raws:
                        out[t].update(matched_by=key[1], refseqs=set(raws),
                                      symbols={sym_of[r] for r in raws if sym_of.get(r)})
    finally:
        conn.close()

    for t, r in out.items():
        if r["matched_by"] is None and r["reason"] is None:
            k = kinds[t]
            if k == MATCH_ENSEMBL_TRANSCRIPT:
                r["reason"] = ("Ensembl transcript not found, or it has no exact RefSeq equivalent; "
                               "enter its gene (Ensembl gene id or symbol) to select all isoforms")
            elif k == MATCH_ENSEMBL_GENE:
                r["reason"] = "Ensembl gene id not found for this species"
            elif k == MATCH_ACCESSION:
                r["reason"] = "RefSeq accession not in this species' reference"
            else:
                r["reason"] = "gene symbol not found for this species"
    return out


def resolve_targets(targets, genome, ref_db_path=None, details=None):
    """Resolve gene symbols / Ensembl ids / RefSeq accessions into RefSeq IDs.

    Returns (resolved, unresolved):
        resolved   -- set of unversioned RefSeq accessions (NM_xxx)
        unresolved -- input tokens (original spelling, first occurrence) that
                      resolved to nothing.
    Accession-shaped tokens are accepted without DB validation. Pass a list as
    `details` to receive one {target, matched_by, symbol, refseq_count, reason}
    per distinct token, in input order.
    """
    db = ref_db_path or DEFAULT_REFERENCE_DB
    tokens = []
    for t in targets:
        t = (t or "").strip()
        if t and t not in tokens:
            tokens.append(t)
    res = _resolve(tokens, genome, db, check_accessions=False)

    resolved, unresolved, seen_upper = set(), [], set()
    for t in tokens:
        r = res[t]
        resolved |= r["refseqs"]
        if r["matched_by"] is None and t.upper() not in seen_upper:
            unresolved.append(t)
        seen_upper.add(t.upper())
        if details is not None:
            details.append({"target": t, "matched_by": r["matched_by"],
                            "symbol": ", ".join(sorted(r["symbols"])) or None,
                            "refseq_count": len(r["refseqs"]), "reason": r["reason"]})
    return resolved, unresolved


def validate_gene_targets(targets, genome, ref_db_path=None):
    """Validate gene target tokens for a species.

    Returns {species, results:[{target, valid, matched_by, symbol,
    refseq_count, reason}], valid_count, invalid}. matched_by is 'symbol',
    'ensembl_gene', 'ensembl_transcript', 'accession' or None. Unlike
    resolve_targets, an accession is valid only if it is present in
    gene_mapping, so "valid" means genuinely in our system."""
    db = ref_db_path or DEFAULT_REFERENCE_DB
    stripped = [(orig, (orig or "").strip()) for orig in targets]
    res = _resolve(sorted({tok for _, tok in stripped if tok}), genome, db, check_accessions=True)

    results, invalid, valid_count = [], [], 0
    for orig, tok in stripped:
        r = res.get(tok) if tok else None
        matched_by = r["matched_by"] if r else None
        if matched_by:
            valid_count += 1
        else:
            invalid.append(orig)
        results.append({
            "target": orig,
            "valid": matched_by is not None,
            "matched_by": matched_by,
            "symbol": (", ".join(sorted(r["symbols"])) or None) if r else None,
            "refseq_count": len(r["refseqs"]) if r else 0,
            "reason": (r["reason"] if r else "empty target"),
        })
    return {
        "species": genome_to_species(genome),
        "results": results,
        "valid_count": valid_count,
        "invalid": invalid,
    }
