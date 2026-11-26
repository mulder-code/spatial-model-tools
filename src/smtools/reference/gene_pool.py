"""Species-agnostic identification of mitochondrial and ribosomal gene products.

WHY A FUNCTION AND NOT A LITERAL REGEX. A hand-written human pattern breaks the
moment the data is mouse (`mt-Co1`, `Rpl13`), zebrafish (`mt-co1`, `rpl13`),
Drosophila (`mt:CoI`, `RpL13`) or C. elegans (`rpl-13`), and every project would
then grow its own slightly different copy. This builds the pattern from named
parts, matches case-insensitively, and covers the naming conventions of the
common model organisms in one place.

WHAT COUNTS AS "RIBOSOMAL". The ribosome's own components only:
  - cytosolic ribosomal proteins      RPL*/RPS*  (+ RPLP0-2, RPSA)
  - mitoribosomal proteins            MRPL*/MRPS*
  - ribosomal RNA                     5S/5.8S/18S/28S/45S and their pseudogenes
  - components whose SYMBOL hides it  FAU (=RPS30), UBA52 (=RPL40), RACK1 (40S),
                                      DAP3 (=MRPS29), AURKAIP1 (=MRPS38),
                                      CHCHD1 (=MRPS37), GADD45GIP1 (=MRPL59),
                                      PTCD3 (=MRPS39)
  - pseudogenes of all of the above

NOT ribosomal, and deliberately kept:
  - translation factors: TUFM TSFM GFM1/2 MTIF2/3 MTRF1/1L MRRF OXA1L ERAL1 NOA1
    RMND1 MALSU1 -- machinery around the ribosome, not subunits of it
  - snRNAs: RN7SK/RN7SKP*, RNU* (484 of these in the pons M2 file alone)
  - ribosome BIOGENESIS factors (RRS1, RRP*, RPF1/2, NOP*, BMS1 ...)
Pass extra=() patterns if a project wants any of these gone too.

FALSE POSITIVES THIS IS BUILT TO AVOID (each one is in the self-test):
  RPS6KA1/RPS6KB1  S6 kinases, signalling            -- not ribosomal proteins
  RPTOR, MTOR      mTOR pathway
  MT1A/MT2A/Mt1    metallothioneins                  -- not mitochondrial
  MTFR1, MTHFD1    nuclear genes starting "MT"
  CHCHD10          distinct ALS gene, not a CHCHD1 pseudogene
  RNASE1, RPN1, RPGR, RPE65
  NDUFA1, COX4I1, ATP5F1A  nuclear-encoded mitochondrial proteins -- these are
                   mitochondrial in LOCALISATION but not mitochondrially ENCODED,
                   so they are not MT gene products

Usage:
    from smtools.reference.gene_pool import GenePoolPolicy, is_excluded_gene, filter_genes
    mask = is_excluded_gene(adata.var_names)          # True = drop
    kept = filter_genes(df, "geneName")               # frame without them
"""
from __future__ import annotations

import re

# ---------------------------------------------------------------- components

# Mitochondrially ENCODED genes. Prefix conventions across species:
#   human/mouse/zebrafish  MT-CO1 / mt-Co1 / mt-co1      (hyphen)
#   Drosophila             mt:CoI                        (colon)
#   some annotations       MT_CO1, MTCO1                 (underscore, or bare)
# The bare form is restricted to the known gene stems so that MTOR, MTFR1 and the
# metallothioneins are not swept up by it.
# Stems used for the BARE form (no separator). tRNA stems are deliberately NOT
# here: "MT" + "TP" matches MTTP, which is microsomal triglyceride transfer
# protein -- a real, unrelated gene. Mitochondrial tRNAs are written with a
# separator in every annotation we have seen (MT-TP, mt-Tp), so they are covered
# by the separator pattern instead. Same reasoning keeps TRN*/RRN* out.
_MT_STEMS_BARE = r"(ATP\d+|CO\d+|CO[I]{1,3}|CYB|ND\d+[A-Z]?|RNR\d+)"
MITO_PATTERNS = [
    r"MT[-:_]\w+",                 # MT-CO1, mt-Co1, mt:CoI, MT_CO1
    rf"MT{_MT_STEMS_BARE}",        # MTCO1, MTND4  (bare, stem-restricted)
    rf"MT{_MT_STEMS_BARE}P\d+",    # MTATP6P1, MTCO1P2  (pseudogenes)
    r"MTRNR\d+L\d+",               # MTRNR2L1..13, nuclear humanin-like copies
]

# Ribosomal proteins. `-?` covers C. elegans rpl-13; the optional single trailing
# letter covers RPS27A / RPL13A; the P<digits> tail covers pseudogenes.
RIBO_PROTEIN_PATTERNS = [
    r"RP[LS]-?\d+[A-Z]?",          # RPL13, RPS27A, rpl-13, RpL13
    r"RP[LS]-?\d+[A-Z]?P\d+",      # RPL13AP5
    r"RPLP\d+[A-Z]?",              # RPLP0, RPLP1, RPLP2
    r"RPLP\d+[A-Z]?P\d+",
    r"RPSA",                       # RPSA (= p40 / laminin receptor)
    r"RPSAP\d+",
    r"MRP[LS]-?\d+[A-Z]?",         # MRPL9, MRPS6
    r"MRP[LS]-?\d+[A-Z]?P\d+",
]

# Ribosomal RNA, including the literal names some references use.
RIBO_RNA_PATTERNS = [
    r"RNA(5S|5-8S|5_8S|18S|28S|45S)\w*",
    r"\d+S_rRNA",                  # 5S_rRNA
    r"\d+_\d+S_rRNA",              # 5_8S_rRNA
    r"(RNA)?(5|5\.8|5-8|18|28|45)S(_)?rRNA\w*",
    r"RRNA\d*",
]

# Ribosome components whose symbol gives no hint, plus their pseudogenes. The
# pseudogene form needs an explicit P<digits> so CHCHD10 is not taken as a
# CHCHD1 pseudogene.
_ALIAS = ["FAU", "UBA52", "RACK1", "GNB2L1",
          "DAP3", "AURKAIP1", "CHCHD1", "GADD45GIP1", "PTCD3"]
RIBO_ALIAS_PATTERNS = [rf"({'|'.join(_ALIAS)})",
                       rf"({'|'.join(_ALIAS)})P\d+"]

# Kept on purpose; the self-test asserts none of these are matched.
KEEP_EXAMPLES = [
    "RPS6KA1", "RPS6KB1", "RPS6KA2", "RPTOR", "MTOR", "RPGR", "RPE65", "RPN1",
    "MTFR1", "MTHFD1", "MTSS1", "MT1A", "MT1E", "MT2A", "Mt1", "Mt2",
    "CHCHD10", "RNASE1", "RNASEH2A", "RN7SK", "RN7SKP114", "RNU1-1",
    "TUFM", "TSFM", "GFM1", "MTIF2", "MTRF1", "MRRF", "OXA1L", "MALSU1",
    "NDUFA1", "COX4I1", "ATP5F1A", "PLP1", "AQP4", "TH", "CLDN5", "GFAP",
    "MTTP",      # microsomal triglyceride transfer protein -- NOT mitochondrial;
                 # a bare "MT"+tRNA-stem pattern takes it, which is why the bare
                 # form is restricted to ATP/CO/CYB/ND/RNR stems
    "MTTPP1", "MTA1", "MTCH1", "MTX1", "MTMR1",
]


# ------------------------------------------------------- curated reference
# gene_pool_<species>.csv (shipped for human in smtools/reference/data, built by
# smtools.reference.hgnc from HGNC). It is the AUTHORITY where it has an opinion; the pattern above only
# supplements it, because HGNC does not name every pseudogene and has no record
# of some symbols at all (5S_rRNA, several MT pseudogenes: 177 of them in the
# pons panel). Together they drop 1,072 of that panel's 26,467 genes.
_ref_cache = {}

# HGNC-verified NOT ribosomal/mitochondrial, but a symbol pattern gets them
# wrong. Applied AFTER matching, so neither source can reintroduce them.
# RPS19BP1 is "ribosomal protein S19 BINDING protein 1" (AROS); the others were
# each caught during development on real data.
CURATED_KEEP = {"RPS19BP1", "RPS6KA1", "RPS6KA2", "RPS6KA3", "RPS6KA4", "RPS6KA5",
                "RPS6KA6", "RPS6KB1", "RPS6KB2", "RPS6KL1",
                "MTTP", "MTOR", "RPTOR", "CHCHD10", "MALSU1"}


def load_reference(species="human"):
    """Curated {SYMBOL: category} for a species; category is 'mito' or 'ribosomal'.

    The category is what lets a run exclude one and keep the other -- without it
    the reference would drop both regardless of what the caller asked for.
    """
    if species in _ref_cache:
        return _ref_cache[species]
    from . import find
    path = find(f"gene_pool_{species}.csv")
    out = {}
    if path:
        try:
            import pandas as pd
            d = pd.read_csv(path)
            cat = (d["category"] if "category" in d.columns
                   else pd.Series("ribosomal", index=d.index))
            out = dict(zip(d["symbol"].astype(str).str.upper(), cat.astype(str)))
        except Exception:                                  # pragma: no cover
            out = {}
    _ref_cache[species] = out
    return out


def gene_pool_regex(mito=True, ribosomal=True, extra=()):
    """Build the exclusion pattern. Case-insensitive; anchored to whole symbols."""
    parts = []
    if mito:
        parts += MITO_PATTERNS
    if ribosomal:
        parts += RIBO_PROTEIN_PATTERNS + RIBO_RNA_PATTERNS + RIBO_ALIAS_PATTERNS
    parts += list(extra)
    if not parts:
        return None
    return r"^(?:" + "|".join(parts) + r")$"


def compile_gene_pool(mito=True, ribosomal=True, extra=()):
    pat = gene_pool_regex(mito, ribosomal, extra)
    return re.compile(pat, re.IGNORECASE) if pat else None


def is_excluded_gene(genes, mito=True, ribosomal=True, extra=(), keep=(),
                     species="human", use_reference=True):
    """Boolean array over `genes`: True where the gene should be DROPPED.

    A gene is dropped if the curated HGNC reference lists it OR the pattern
    matches it, and it is not in CURATED_KEEP or the caller's `keep`.
    """
    rx = compile_gene_pool(mito, ribosomal, extra)
    ref = load_reference(species) if use_reference else set()
    keep_set = {str(k).upper() for k in keep} | CURATED_KEEP
    try:
        import numpy as np
        arr = np.asarray(genes, dtype=object)
        return np.array([_hit(str(g), rx, ref, keep_set, mito, ribosomal)
                         for g in arr], dtype=bool)
    except ImportError:                                   # pragma: no cover
        return [_hit(str(g), rx, ref, keep_set, mito, ribosomal) for g in genes]


def _hit(g, rx, ref, keep_set, mito=True, ribosomal=True):
    u = g.upper()
    if u in keep_set:
        return False
    cat = ref.get(u) if ref else None
    if cat is not None:
        # The reference is categorised precisely so a run can drop one class and
        # keep the other (see load_reference). Testing mere MEMBERSHIP ignored the
        # caller's flags, so is_excluded_gene(mito=True, ribosomal=False) returned
        # the same mask as (mito=False, ribosomal=True) -- both classes, always.
        # Honour the category, exactly as GenePoolPolicy._reason does; a symbol
        # whose category this run KEEPS still falls through to the pattern, which
        # is itself built from the same flags.
        if cat == "mito" and mito:
            return True
        if cat == "ribosomal" and ribosomal:
            return True
    return bool(rx.match(g)) if rx is not None else False


def filter_genes(obj, column=None, **kw):
    """Drop MT/ribosomal genes from a DataFrame, Series, Index or plain sequence.

    `column` names the gene column of a DataFrame; without it the index is used,
    which is how the M2 spatial frame is laid out.
    """
    import pandas as pd
    if isinstance(obj, pd.DataFrame):
        names = obj[column] if column else obj.index.to_series()
        return obj.loc[~is_excluded_gene(names.astype(str).to_numpy(), **kw)]
    if isinstance(obj, (pd.Series, pd.Index)):
        m = is_excluded_gene(pd.Series(obj).astype(str).to_numpy(), **kw)
        return obj[~m]
    return [g for g, bad in zip(obj, is_excluded_gene(obj, **kw)) if not bad]


# --------------------------------------------------------------- the policy

class GenePoolPolicy:
    """What leaves the gene pool for one run, and why.

    The pipeline evaluates its OWN genes through this rather than applying a
    fixed list: two datasets of the same species can carry different panels, and
    the decision plus its reason is what should be recorded with the results.

        policy = GenePoolPolicy(species="human", mito=True, ribosomal=True)
        table  = policy.evaluate(adata.var["geneName"])   # per-gene decision
        keepers = adata[:, ~policy.mask(adata.var["geneName"])]

    Sources, in order of authority:
      curated   the HGNC-derived reference for the species (reference/*.csv)
      pattern   the cross-species symbol pattern, for what the reference does
                not name (pseudogenes, symbols absent from HGNC, other species)
      keep      a veto applied last, so neither source can reintroduce a gene
                known not to belong (RPS19BP1, RPS6KA1, MTTP ...)
    """

    def __init__(self, species="human", mito=True, ribosomal=True,
                 extra=(), keep=(), use_reference=True):
        self.species = species
        self.mito = bool(mito)
        self.ribosomal = bool(ribosomal)
        self.extra = tuple(extra)
        self.keep = {str(k).upper() for k in keep} | CURATED_KEEP
        self.use_reference = bool(use_reference)
        self._rx = compile_gene_pool(self.mito, self.ribosomal, self.extra)
        self._ref = load_reference(species) if (use_reference and species) else set()

    # a policy that excludes nothing is falsy, so callers can skip the work
    def __bool__(self):
        return bool(self.mito or self.ribosomal or self.extra)

    def __repr__(self):
        return (f"GenePoolPolicy(species={self.species!r}, mito={self.mito}, "
                f"ribosomal={self.ribosomal}, extra={len(self.extra)}, "
                f"reference={len(self._ref)} symbols)")

    def _reason(self, g):
        """('' , None) when kept; (reason, source) when dropped."""
        u = str(g).upper()
        if u in self.keep:
            return "", None
        if self._ref:
            cat = self._ref.get(u)
            if cat == "mito" and self.mito:
                return "curated_mitochondrial", "curated"
            if cat == "ribosomal" and self.ribosomal:
                return "curated_ribosomal", "curated"
        if self._rx is not None and self._rx.match(str(g)):
            if self.mito and re.match(_MITO_ONLY_RX, str(g), re.IGNORECASE):
                return "pattern_mitochondrial", "pattern"
            return "pattern_ribosomal", "pattern"
        return "", None

    def mask(self, genes):
        """Boolean array, True where the gene is dropped."""
        import numpy as np
        if not self:
            return np.zeros(len(list(genes)), dtype=bool)
        return np.array([bool(self._reason(g)[1]) for g in genes], dtype=bool)

    def evaluate(self, genes):
        """Per-gene decision table: gene, excluded, reason, source."""
        import pandas as pd
        rows = []
        for g in genes:
            reason, src = self._reason(g)
            # "excluded", not "drop": a column called drop shadows
            # DataFrame.drop, so df.drop silently returns the method
            rows.append({"gene": str(g), "excluded": src is not None,
                         "reason": reason or "kept", "source": src or "-"})
        return pd.DataFrame(rows)

    def report(self, genes, path=None, label=""):
        """Evaluate, print a summary, and optionally write the table."""
        t = self.evaluate(genes)
        n, d = len(t), int(t["excluded"].sum())
        print(f"  gene pool{' [' + label + ']' if label else ''}: {self!r}", flush=True)
        print(f"  gene pool: {d:,} of {n:,} genes dropped ({100*d/max(n,1):.1f}%)",
              flush=True)
        for reason, c in t.loc[t["excluded"], "reason"].value_counts().items():
            print(f"      {reason:<24} {c:>6}", flush=True)
        if path:
            import os as _os
            _os.makedirs(_os.path.dirname(path), exist_ok=True)
            t.to_csv(path, index=False)
            print(f"  gene pool: decisions written to {path}", flush=True)
        return t


# used only to label a pattern hit as mitochondrial rather than ribosomal
_MITO_ONLY_RX = r"^(?:" + "|".join(MITO_PATTERNS) + r")$"


def self_test(verbose=True):
    """Assert the behaviour on symbols from five species."""
    drop = [
        "MT-CO1", "MT-ND4", "MT-RNR2", "MT-TV", "MTATP6P1", "MTCO1P2",
        "RPL13", "RPS27A", "RPL13AP5", "RPLP0", "RPSA", "RPSAP58",
        "MRPL9", "MRPS6", "5S_rRNA", "5_8S_rRNA", "RNA5SP106",
        "FAU", "UBA52", "RACK1", "DAP3", "AURKAIP1", "CHCHD1",
        "GADD45GIP1", "PTCD3", "FAUP1", "UBA52P3", "RACK1P1", "MTRNR2L8",
        "RPL22L1", "RPL26L1", "RPL36AL", "RPL7L1", "RPS4Y1",   # HGNC-only
        "mt-Co1", "mt-Nd4", "mt-Rnr2", "Rpl13", "Rps27a", "Mrpl9", "Fau",
        "Uba52", "Rack1", "Dap3",
        "mt-co1", "rpl13", "rps27a", "mrpl9",
        "mt:CoI", "RpL13", "RpS27A", "mRpL9",
        "rpl-13", "rps-27", "mrpl-9",
    ]
    pol = GenePoolPolicy()
    bad_drop = [g for g in drop if not pol.mask([g])[0]]
    bad_keep = [g for g in KEEP_EXAMPLES + ["RPS19BP1", "RIMKLBP2", "RRP7BP"]
                if pol.mask([g])[0]]
    if verbose:
        print(f"gene_pool self-test: {len(drop)} must drop, "
              f"{len(KEEP_EXAMPLES)+3} must be kept   [{pol!r}]")
        print(f"  missed (should have dropped): {bad_drop or 'none'}")
        print(f"  wrongly dropped (should keep): {bad_keep or 'none'}")
    assert not bad_drop, f"failed to exclude: {bad_drop}"
    assert not bad_keep, f"wrongly excluded: {bad_keep}"

    # the switches must work independently -- PATTERN path
    mito_only = GenePoolPolicy(mito=True, ribosomal=False, use_reference=False)
    ribo_only = GenePoolPolicy(mito=False, ribosomal=True, use_reference=False)
    assert mito_only.mask(["MT-CO1"])[0] and not mito_only.mask(["RPL13"])[0]
    assert ribo_only.mask(["RPL13"])[0] and not ribo_only.mask(["MT-CO1"])[0]
    assert not GenePoolPolicy(mito=False, ribosomal=False)

    # ...and with the REFERENCE ON, which is where they used to fail silently.
    # The old check above passes use_reference=False, so it exercised only the
    # pattern and never the reference; is_excluded_gene consulted the reference by
    # MEMBERSHIP, ignoring both flags, and returned the same mask for mito-only as
    # for ribosomal-only. Every probe below is reference-listed in one category.
    probe = ["MT-CO1", "MT-ND4", "MT-RNR2", "RPL13", "RPS27A", "MRPL9", "FAU"]
    for name, m_only, r_only, both in (
            ("GenePoolPolicy",
             GenePoolPolicy(mito=True, ribosomal=False).mask(probe),
             GenePoolPolicy(mito=False, ribosomal=True).mask(probe),
             GenePoolPolicy().mask(probe)),
            ("is_excluded_gene",
             is_excluded_gene(probe, mito=True, ribosomal=False),
             is_excluded_gene(probe, mito=False, ribosomal=True),
             is_excluded_gene(probe))):
        overlap = [g for g, a, b in zip(probe, m_only, r_only) if a and b]
        assert not overlap, f"{name}: mito-only and ribosomal-only both drop {overlap}"
        assert ((m_only | r_only) == both).all(), (
            f"{name}: the two single-class masks must reconstruct the full exclusion")
        assert m_only.any() and r_only.any(), f"{name}: a single-class request dropped nothing"
        if verbose:
            print(f"  {name}: mito-only drops {int(m_only.sum())}, "
                  f"ribosomal-only {int(r_only.sum())}, both {int(both.sum())} of {len(probe)}")
    if verbose:
        print("  mito-only / ribosomal-only / neither: OK")
        print("  PASS")
    return True


if __name__ == "__main__":
    self_test()
