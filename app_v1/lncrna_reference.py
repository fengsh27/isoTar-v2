"""Validate user-supplied lncRNA targets against the lncRNA reference index.

The mir-lncrna workflow targets Ensembl/FlyBase/WormBase lncRNA transcripts,
which do not live in reference_mapping.db (that DB is RefSeq/gene-symbol for the
mRNA flow). Valid lncRNA transcript and gene ids come from the reference FASTAs
(v2/opt/reference_files/*_lncRNAs.fasta) and are indexed into lncrna_reference.db
by reference_mapping/build_lncrna_db.py -- schema (species, transcript_id, gene),
plus lncrna_gene (species, gene, symbol, description) for labelling results.

Kept Flask-free (like target_resolver.py) so it can be unit-tested and reused by
the build script without importing the app.
"""

import os
import re
import sqlite3

from app_v1.target_resolver import genome_to_species

DEFAULT_LNCRNA_DB = os.environ.get(
    "ISOTAR_LNCRNA_REFERENCE_DB",
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "lncrna_reference.db"),
)

# lncRNA target ids across species: Ensembl transcript/gene (ENST/ENSG,
# ENSMUST/ENSMUSG, ENSCAFT/ENSCAFG, ...) and FlyBase (FBtr/FBgn) carry a numeric
# '.<version>' suffix that users usually omit -- strip it so 'ENST00000761542'
# matches the stored 'ENST00000761542.1'. WormBase names (Y51H4A.27, WBGene...)
# have no version and are left intact (the '.27' is part of the name). This is
# the single normalization applied identically at DB-build and validation time.
_LNCRNA_ID_RE = re.compile(r'^(ENS[A-Z]{0,6}[TG]\d+|FB(?:tr|gn)\d+)(?:\.\d+)?')

# SQLite caps a statement at 999 bound parameters; keep IN() batches under that.
_SQL_CHUNK = 900


def normalize_lncrna_id(token):
    """Return a lncRNA transcript OR gene id with any Ensembl/FlyBase version
    suffix removed. WormBase names are returned unchanged. None for empty input."""
    if not token:
        return None
    t = token.strip()
    if not t:
        return None
    m = _LNCRNA_ID_RE.match(t)
    if m:
        return m.group(1)
    return t.split()[0]


def _chunks(seq, size):
    for i in range(0, len(seq), size):
        yield seq[i:i + size]


def _lncrna_invalid_reason(species):
    return ("not found for species {} as a lncRNA transcript id, gene id or gene "
            "symbol".format(species))


def validate_lncrna_targets(targets, genome, db_path=None):
    """Validate lncRNA target tokens against the lncRNA reference for a species.

    A token is valid when its version-normalized form is a transcript_id or gene
    of the species in lncrna_reference (Ensembl/FlyBase namespaces are disjoint,
    so there is no ambiguity), or when it is a gene symbol in lncrna_gene
    (case-insensitive; MALAT1, Malat1 and malat1 all resolve). A symbol that
    names several genes (alternate-locus copies) selects all of them.

    Returns a dict:
        {species, results, valid_count, invalid, resolved}
    results: one per input token, in order:
        {target, valid, matched_by, genes, symbol, transcript_count, reason}
        matched_by: 'transcript' | 'gene' | 'symbol' | None
        genes:      the gene id(s) the token names ([] for an unknown gene)
        symbol:     the gene's symbol when the reference knows one
        transcript_count: how many transcripts the token selects
        reason:     why an invalid token failed (None when valid)
    resolved: the sorted, deduplicated ids to write to targets.txt -- transcript
        and gene ids as normalized, symbols replaced by their gene ids -- so the
        FASTA filter (which matches transcript OR gene per header) needs no
        symbol knowledge."""
    db = db_path or DEFAULT_LNCRNA_DB
    species = genome_to_species(genome)

    # Preserve original tokens/order for the response; query each distinct
    # normalized id once.
    order = [(orig, (orig or "").strip()) for orig in targets]
    to_query = []
    seen = set()
    for _orig, tok in order:
        if not tok:
            continue
        nz = normalize_lncrna_id(tok)
        if nz and nz not in seen:
            seen.add(nz)
            to_query.append(nz)

    matched = {}        # normalized id -> 'transcript' | 'gene' | 'symbol'
    genes_of = {}       # normalized id -> [gene id, ...]
    symbol_of = {}      # gene id -> symbol
    tx_count_of = {}    # gene id -> number of transcripts
    if to_query and os.path.exists(db):
        conn = sqlite3.connect(db)
        try:
            c = conn.cursor()
            for chunk in _chunks(to_query, _SQL_CHUNK):
                qmarks = ",".join(["?"] * len(chunk))
                c.execute(
                    "SELECT DISTINCT transcript_id, gene FROM lncrna_reference "
                    "WHERE species = ? AND transcript_id IN ({})".format(qmarks),
                    [species] + chunk,
                )
                for tx, gene in c.fetchall():
                    matched[tx] = "transcript"
                    genes_of[tx] = [gene] if gene else []
            for chunk in _chunks(to_query, _SQL_CHUNK):
                qmarks = ",".join(["?"] * len(chunk))
                c.execute(
                    "SELECT DISTINCT gene FROM lncrna_reference "
                    "WHERE species = ? AND gene IN ({})".format(qmarks),
                    [species] + chunk,
                )
                for (g,) in c.fetchall():
                    if g not in matched:  # a transcript hit takes precedence
                        matched[g] = "gene"
                        genes_of[g] = [g]
            # Gene symbols, for whatever is still unmatched and could be one
            # (ids never contain spaces either, so only the match set differs).
            unmatched = [t for t in to_query if t not in matched]
            if unmatched:
                by_upper = {}
                for t in unmatched:
                    by_upper.setdefault(t.upper(), []).append(t)
                try:
                    for chunk in _chunks(sorted(by_upper), _SQL_CHUNK):
                        qmarks = ",".join(["?"] * len(chunk))
                        c.execute(
                            "SELECT gene, symbol FROM lncrna_gene WHERE species = ? "
                            "AND symbol <> '' AND upper(symbol) IN ({})".format(qmarks),
                            [species] + chunk,
                        )
                        for gene, symbol in c.fetchall():
                            for t in by_upper.get(symbol.upper(), ()):
                                matched[t] = "symbol"
                                genes_of.setdefault(t, []).append(gene)
                            symbol_of[gene] = symbol
                except sqlite3.OperationalError:   # no lncrna_gene table (older build)
                    pass
            all_genes = sorted({g for gs in genes_of.values() for g in gs})
            for chunk in _chunks(all_genes, _SQL_CHUNK):
                qmarks = ",".join(["?"] * len(chunk))
                c.execute(
                    "SELECT gene, COUNT(DISTINCT transcript_id) FROM lncrna_reference "
                    "WHERE species = ? AND gene IN ({}) GROUP BY gene".format(qmarks),
                    [species] + chunk,
                )
                for gene, n in c.fetchall():
                    tx_count_of[gene] = n
                try:
                    c.execute(
                        "SELECT gene, symbol FROM lncrna_gene WHERE species = ? "
                        "AND symbol <> '' AND gene IN ({})".format(qmarks),
                        [species] + chunk,
                    )
                    for gene, symbol in c.fetchall():
                        symbol_of.setdefault(gene, symbol)
                except sqlite3.OperationalError:
                    pass
        finally:
            conn.close()

    results = []
    invalid = []
    resolved = set()
    valid_count = 0
    for orig, tok in order:
        nz = normalize_lncrna_id(tok) if tok else None
        mb = matched.get(nz) if nz else None
        genes = sorted(set(genes_of.get(nz, []))) if mb else []
        if mb == "transcript":
            count = 1
            resolved.add(nz)
        elif mb:
            count = sum(tx_count_of.get(g, 0) for g in genes)
            resolved.update(genes)
        else:
            count = 0
        symbol = None
        for g in genes:
            if symbol_of.get(g):
                symbol = symbol_of[g]
                break
        if mb:
            valid_count += 1
        else:
            invalid.append(orig)
        results.append({
            "target": orig,
            "valid": mb is not None,
            "matched_by": mb,
            "genes": genes,
            "symbol": symbol,
            "transcript_count": count,
            "reason": None if mb else _lncrna_invalid_reason(species),
        })

    return {
        "species": species,
        "results": results,
        "valid_count": valid_count,
        "invalid": invalid,
        "resolved": sorted(resolved),
    }


def lncrna_gene_info(transcript_ids, genome, db_path=None):
    """Gene identity of lncRNA transcripts, for labelling results.

    Returns {transcript_id: (gene, symbol, description)} keyed by the ids as
    given; gene/symbol/description are None when unknown. Ids are looked up
    version-normalized. A database built before lncrna_gene existed yields
    genes without symbols rather than failing."""
    db = db_path or DEFAULT_LNCRNA_DB
    species = genome_to_species(genome)
    ids = [t for t in transcript_ids if t]
    out = dict((t, (None, None, None)) for t in ids)
    if not ids or not os.path.exists(db):
        return out
    norm_of = dict((t, normalize_lncrna_id(t)) for t in ids)
    gene_of, info_of = {}, {}
    conn = sqlite3.connect(db)
    try:
        norms = sorted(set(norm_of.values()))
        for chunk in _chunks(norms, _SQL_CHUNK):
            q = ",".join(["?"] * len(chunk))
            for tx, gene in conn.execute(
                    "SELECT transcript_id, gene FROM lncrna_reference WHERE species = ? "
                    "AND transcript_id IN ({})".format(q), [species] + chunk):
                if gene:
                    gene_of.setdefault(tx, gene)
        try:
            for chunk in _chunks(sorted(set(gene_of.values())), _SQL_CHUNK):
                q = ",".join(["?"] * len(chunk))
                for gene, symbol, description in conn.execute(
                        "SELECT gene, symbol, description FROM lncrna_gene WHERE species = ? "
                        "AND gene IN ({})".format(q), [species] + chunk):
                    info_of[gene] = (symbol, description)
        except sqlite3.OperationalError:   # no lncrna_gene table (older build)
            pass
    finally:
        conn.close()
    for t in ids:
        gene = gene_of.get(norm_of[t])
        symbol, description = info_of.get(gene, (None, None))
        out[t] = (gene, symbol, description)
    return out
