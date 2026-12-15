"""RDKit chemistry: product enumeration and reagent descriptors.

Petasis borono-Mannich on an alpha-hydroxy aldehyde (the sugar):

    R-CH(OH)-CHO  +  HNR'R''  +  Ar-B(OH)2
        -> R-CH(OH)-CH(Ar)-NR'R''  +  B(OH)3

Net atom balance: product = sugar + amine + boron reagent - boron
by-product. The water released on iminium formation is consumed again
forming the ate complex, so the direct adduct loses NO net water. Cyclised
variants (-H2O, -2 H2O) are computed as additional candidate masses,
because Petasis adducts on sugars frequently cyclise.

The product is assembled by joining fragments rather than by a reaction
SMARTS, so it behaves identically for boronic acids and for pinacol
esters, where boron sits inside a ring.
"""

from __future__ import annotations

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

PROTON = 1.007276
NA = 22.989218
H2O = 18.010565

# Nucleophilic site of the amine, in priority order. The first pattern
# that matches wins; multiple matches of the same rule raise a warning.
AMINE_PATTERNS = [
    ("primary", "[NX3;H2;!$(N-[C,S]=[O,S,N]);!$(N-N);!$(N-O)]"),
    ("secondary", "[NX3;H1;!$(N-[C,S]=[O,S,N]);!$(N-N);!$(N-O);!a]"),
    ("azole_NH", "[nX3;H1]"),
]

ALDEHYDE_PATTERN = "[CX3H1](=[OX1])[#6]"
BORON_PATTERN = "[#5]"


def _mol(smiles: str) -> Chem.Mol:
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ValueError(f"Invalid SMILES: {smiles!r}")
    return m


def _add_dummy(em: Chem.RWMol, atom_idx: int, map_num: int) -> None:
    dummy = Chem.Atom(0)
    dummy.SetAtomMapNum(map_num)
    d = em.AddAtom(dummy)
    em.AddBond(atom_idx, d, Chem.BondType.SINGLE)


def _finalize(em: Chem.RWMol) -> Chem.Mol:
    m = em.GetMol()
    for a in m.GetAtoms():
        if a.GetAtomicNum() in (6, 7) and not a.GetNoImplicit():
            a.SetNumExplicitHs(0)
    Chem.SanitizeMol(m)
    return m


def aldehyde_fragment(smiles: str) -> Chem.Mol:
    """Sugar -> fragment whose carbonyl C carries [*:1] (N) and [*:2] (Ar)."""
    mol = _mol(smiles)
    matches = mol.GetSubstructMatches(Chem.MolFromSmarts(ALDEHYDE_PATTERN))
    if not matches:
        raise ValueError(f"No free aldehyde in {smiles!r} (cyclic form?)")
    c_idx, o_idx = matches[0][0], matches[0][1]

    em = Chem.RWMol(mol)
    em.GetAtomWithIdx(c_idx).SetNoImplicit(False)
    em.GetAtomWithIdx(c_idx).SetNumExplicitHs(1)
    em.RemoveAtom(o_idx)
    c_idx -= 1 if o_idx < c_idx else 0
    _add_dummy(em, c_idx, 1)
    _add_dummy(em, c_idx, 2)
    return _finalize(em)


def amine_fragment(smiles: str) -> tuple[Chem.Mol, str, int]:
    """Amine -> (fragment with [*:1] on N, amine class, number of candidate sites)."""
    mol = _mol(smiles)
    for label, smarts in AMINE_PATTERNS:
        matches = mol.GetSubstructMatches(Chem.MolFromSmarts(smarts))
        if matches:
            n_idx = matches[0][0]
            em = Chem.RWMol(mol)
            a = em.GetAtomWithIdx(n_idx)
            a.SetNoImplicit(False)
            a.SetNumExplicitHs(max(0, a.GetTotalNumHs() - 1))
            _add_dummy(em, n_idx, 1)
            return _finalize(em), label, len(matches)
    raise ValueError(f"No nucleophilic N-H in {smiles!r}")


def boron_fragment(smiles: str) -> tuple[Chem.Mol, str]:
    """Boron reagent -> (migrating group carrying [*:2], reagent type)."""
    mol = _mol(smiles)
    b_matches = mol.GetSubstructMatches(Chem.MolFromSmarts(BORON_PATTERN))
    if not b_matches:
        raise ValueError(f"No boron in {smiles!r}")
    b_idx = b_matches[0][0]
    b_atom = mol.GetAtomWithIdx(b_idx)

    carbons = [n.GetIdx() for n in b_atom.GetNeighbors() if n.GetAtomicNum() == 6]
    if len(carbons) != 1:
        raise ValueError(f"Expected exactly one C bonded to B in {smiles!r}")
    c_idx = carbons[0]
    kind = "ester" if b_atom.IsInRing() else "acid"

    em = Chem.RWMol(mol)
    em.RemoveBond(b_idx, c_idx)
    keep = next(f for f in Chem.GetMolFrags(em) if c_idx in f)
    drop = sorted(set(range(em.GetNumAtoms())) - set(keep), reverse=True)
    for idx in drop:
        em.RemoveAtom(idx)
    new_c = c_idx - sum(1 for d in drop if d < c_idx)
    _add_dummy(em, new_c, 2)
    return _finalize(em), kind


def petasis_product(sugar_smiles: str, amine_smiles: str, boron_smiles: str) -> Chem.Mol:
    """Direct Petasis adduct from the three component SMILES."""
    sugar = aldehyde_fragment(sugar_smiles)
    amine, _, _ = amine_fragment(amine_smiles)
    aryl, _ = boron_fragment(boron_smiles)
    joined = Chem.molzip(Chem.molzip(sugar, amine), aryl)
    Chem.SanitizeMol(joined)
    return joined


def mass_table(mol: Chem.Mol) -> dict[str, float | str]:
    """Formula plus candidate masses: direct adduct and cyclised variants."""
    exact = Descriptors.ExactMolWt(mol)
    return {
        "product_smiles": Chem.MolToSmiles(mol),
        "product_formula": rdMolDescriptors.CalcMolFormula(mol),
        "product_mw": Descriptors.MolWt(mol),
        "product_exact_mass": exact,
        "mz_M+H": exact + PROTON,
        "mz_M+Na": exact + NA,
        # dehydration / cyclisation of the adduct onto the sugar
        "mz_M+H_-H2O": exact - H2O + PROTON,
        "mz_M+H_-2H2O": exact - 2 * H2O + PROTON,
    }


# ----------------------------------------------------------------- descriptors


def _uv_assessment(mol: Chem.Mol) -> tuple[bool, str]:
    """Rough call on whether the reagent has a usable chromophore at 210-280 nm.

    This matters here: the sugar does not absorb, so all UV quantitation
    rests on the chromophore contributed by the boron reagent (or the
    amine). Where that chromophore CHANGES on reaction (an alkenyl
    boronate loses its B-C=C conjugation), UV area stops being comparable
    between reagent and product.
    """
    if rdMolDescriptors.CalcNumAromaticRings(mol):
        return True, "aromatic"
    if mol.HasSubstructMatch(Chem.MolFromSmarts("C=C")) or mol.HasSubstructMatch(
        Chem.MolFromSmarts("C#C")
    ):
        return True, "weak_alkene_alkyne"
    return False, "none"


def reagent_descriptors(smiles: str, role: str) -> dict:
    mol = _mol(smiles)
    uv, chromophore = _uv_assessment(mol)
    d = {
        "calc_mw": Descriptors.MolWt(mol),
        "clogp": Crippen.MolLogP(mol),
        "tpsa": rdMolDescriptors.CalcTPSA(mol),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
        "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "heteroaromatic": mol.HasSubstructMatch(Chem.MolFromSmarts("[n,o,s]")),
        "uv_active": uv,
        "chromophore": chromophore,
        "n_heavy_atoms": mol.GetNumHeavyAtoms(),
        "fraction_csp3": rdMolDescriptors.CalcFractionCSP3(mol),
    }

    if role == "boron":
        frag, kind = boron_fragment(smiles)
        core = Chem.DeleteSubstructs(frag, Chem.MolFromSmarts("[#0]"))
        Chem.SanitizeMol(core)
        ipso = next(
            (a for a in frag.GetAtoms() if any(n.GetAtomicNum() == 0 for n in a.GetNeighbors())),
            None,
        )
        d.update(
            {
                "boron_type": kind,
                "migrating_group": Chem.MolToSmiles(core),
                "migrating_class": _migrating_class(frag, ipso),
                # substitution ortho to the ipso carbon: steric load
                "ortho_substituted": _ortho_substituted(frag, ipso),
                "ewg_count": len(
                    frag.GetSubstructMatches(
                        Chem.MolFromSmarts(
                            "[F,Cl,Br,I,$(C(F)(F)F),$(C#N),$([N+](=O)[O-])]"
                        )
                    )
                ),
                "edg_count": len(
                    frag.GetSubstructMatches(
                        Chem.MolFromSmarts(
                            "[$([OX2][CH3]),$([OX2H]),$([NX3;H2,H1][c])]"
                        )
                    )
                ),
            }
        )
    elif role == "amine":
        _, amine_class, n_sites = amine_fragment(smiles)
        d.update(
            {
                "amine_class": amine_class,
                "amine_ambiguous_sites": n_sites,
                "aniline_like": mol.HasSubstructMatch(Chem.MolFromSmarts("[NX3;H1,H2][c]")),
            }
        )
    return d


def _migrating_class(frag: Chem.Mol, ipso) -> str:
    if ipso is None:
        return "unknown"
    if ipso.GetIsAromatic():
        return (
            "heteroaryl"
            if any(a.GetIsAromatic() and a.GetAtomicNum() != 6 for a in frag.GetAtoms())
            else "aryl"
        )
    if ipso.GetHybridization() == Chem.HybridizationType.SP2:
        return "alkenyl"
    return "alkyl"


def _ortho_substituted(frag: Chem.Mol, ipso) -> bool:
    if ipso is None or not ipso.GetIsAromatic():
        return False
    for nb in ipso.GetNeighbors():
        if not nb.GetIsAromatic():
            continue
        if [x for x in nb.GetNeighbors() if x.GetAtomicNum() > 1 and not x.GetIsAromatic()]:
            return True
    return False


def annotate_reagents(reagents: pd.DataFrame) -> pd.DataFrame:
    """Append descriptor columns to the reagent table."""
    rows = []
    for rec in reagents.to_dict("records"):
        try:
            rows.append(reagent_descriptors(rec["smiles"], rec["role"]))
        except Exception as exc:  # odd reagent: flag it, do not break the run
            rows.append({"descriptor_error": str(exc)})
    return pd.concat([reagents.reset_index(drop=True), pd.DataFrame(rows)], axis=1)


def enumerate_reactions(plate_map: pd.DataFrame, reagents: pd.DataFrame) -> pd.DataFrame:
    """One row per reaction with expected product, formula and candidate m/z."""
    smiles_of = dict(zip(reagents["reagent_id"], reagents["smiles"]))
    keys = ["plate_id", "well", "reaction_id"]

    wide = (
        plate_map.pivot_table(index=keys, columns="role", values="reagent_id", aggfunc="first")
        .reset_index()
        .rename_axis(None, axis=1)
    )

    records = []
    for rec in wide.to_dict("records"):
        out = dict(rec)
        try:
            prod = petasis_product(
                smiles_of[rec["sugar"]], smiles_of[rec["amine"]], smiles_of[rec["boron"]]
            )
            out.update(mass_table(prod))
            out["enumeration_ok"] = True
            out["enumeration_note"] = ""
        except Exception as exc:
            out["enumeration_ok"] = False
            out["enumeration_note"] = str(exc)
        records.append(out)

    return pd.DataFrame(records)
