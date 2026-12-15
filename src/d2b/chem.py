"""Quimica con RDKit: enumeracion del producto y descriptores de reactivos.

Petasis borono-Mannich con un alfa-hidroxi aldehido (el azucar):

    R-CH(OH)-CHO  +  HNR'R''  +  Ar-B(OH)2
        -> R-CH(OH)-CH(Ar)-NR'R''  +  B(OH)3

Balance atomico neto: producto = azucar + amina + reactivo de boro - grupo
borado. El agua liberada al formar el iminio se consume al formar el "ate
complex", por lo que NO hay perdida neta de agua en el aducto directo.
Las variantes ciclicas (- H2O, - 2 H2O) se calculan ademas como masas
candidatas, porque los Petasis sobre azucares ciclan con frecuencia.

El producto se construye por union de fragmentos (no por SMARTS de
reaccion) para que funcione igual con acidos boronicos y con esteres de
pinacol, donde el boro forma parte de un ciclo.
"""

from __future__ import annotations

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

PROTON = 1.007276
NA = 22.989218
H2O = 18.010565

# Sitio nucleofilo de la amina, en orden de prioridad. El primero que
# encaje manda; si encajan varias posiciones de la misma regla se avisa.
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
        raise ValueError(f"SMILES invalido: {smiles!r}")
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
    """Azucar -> fragmento con el C carbonilico portando [*:1] (N) y [*:2] (Ar)."""
    mol = _mol(smiles)
    matches = mol.GetSubstructMatches(Chem.MolFromSmarts(ALDEHYDE_PATTERN))
    if not matches:
        raise ValueError(f"Sin aldehido libre en {smiles!r} (forma ciclica?)")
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
    """Amina -> (fragmento con [*:1] en N, clase de amina, n sitios ambiguos)."""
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
    raise ValueError(f"Sin N-H nucleofilo en {smiles!r}")


def boron_fragment(smiles: str) -> tuple[Chem.Mol, str]:
    """Reactivo de boro -> (grupo migrante con [*:2], tipo de reactivo)."""
    mol = _mol(smiles)
    b_matches = mol.GetSubstructMatches(Chem.MolFromSmarts(BORON_PATTERN))
    if not b_matches:
        raise ValueError(f"Sin boro en {smiles!r}")
    b_idx = b_matches[0][0]
    b_atom = mol.GetAtomWithIdx(b_idx)

    carbons = [n.GetIdx() for n in b_atom.GetNeighbors() if n.GetAtomicNum() == 6]
    if len(carbons) != 1:
        raise ValueError(f"Se esperaba un unico C unido a B en {smiles!r}")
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
    """Aducto directo de Petasis a partir de los tres SMILES."""
    sugar = aldehyde_fragment(sugar_smiles)
    amine, _, _ = amine_fragment(amine_smiles)
    aryl, _ = boron_fragment(boron_smiles)
    joined = Chem.molzip(Chem.molzip(sugar, amine), aryl)
    Chem.SanitizeMol(joined)
    return joined


def mass_table(mol: Chem.Mol) -> dict[str, float | str]:
    """Formula y masas candidatas: aducto directo y variantes ciclicas."""
    exact = Descriptors.ExactMolWt(mol)
    out = {
        "product_smiles": Chem.MolToSmiles(mol),
        "product_formula": rdMolDescriptors.CalcMolFormula(mol),
        "product_mw": Descriptors.MolWt(mol),
        "product_exact_mass": exact,
        "mz_M+H": exact + PROTON,
        "mz_M+Na": exact + NA,
        # variantes por ciclacion/deshidratacion del aducto sobre el azucar
        "mz_M+H_-H2O": exact - H2O + PROTON,
        "mz_M+H_-2H2O": exact - 2 * H2O + PROTON,
    }
    return out


# ---------------------------------------------------------------- descriptores


def _uv_assessment(mol: Chem.Mol) -> tuple[bool, str]:
    """Aproxima si el reactivo tiene cromoforo util a ~210-280 nm.

    Importante en este screening: el azucar no absorbe, asi que toda
    cuantificacion por UV se apoya en el cromoforo que aporta el boronico
    (o la amina). Si ese cromoforo CAMBIA al reaccionar (p. ej. un
    alquenilboronico pierde la conjugacion B-C=C), el area UV deja de ser
    comparable entre reactivo y producto.
    """
    n_arom = rdMolDescriptors.CalcNumAromaticRings(mol)
    if n_arom:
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
                # sustitucion en orto al carbono ipso: impedimento esterico
                "ortho_substituted": _ortho_substituted(frag, ipso),
                "ewg_count": len(
                    frag.GetSubstructMatches(Chem.MolFromSmarts("[F,Cl,Br,I,$(C(F)(F)F),$(C#N),$([N+](=O)[O-])]"))
                ),
                "edg_count": len(
                    frag.GetSubstructMatches(Chem.MolFromSmarts("[$([OX2][CH3]),$([OX2H]),$([NX3;H2,H1][c])]"))
                ),
            }
        )
    elif role == "amine":
        _, amine_class, n_sites = amine_fragment(smiles)
        d.update(
            {
                "amine_class": amine_class,
                "amine_ambiguous_sites": n_sites,
                "aniline_like": mol.HasSubstructMatch(
                    Chem.MolFromSmarts("[NX3;H1,H2][c]")
                ),
            }
        )
    return d


def _migrating_class(frag: Chem.Mol, ipso) -> str:
    if ipso is None:
        return "unknown"
    if ipso.GetIsAromatic():
        return "heteroaryl" if any(
            a.GetIsAromatic() and a.GetAtomicNum() != 6 for a in frag.GetAtoms()
        ) else "aryl"
    if ipso.GetHybridization() == Chem.HybridizationType.SP2:
        return "alkenyl"
    return "alkyl"


def _ortho_substituted(frag: Chem.Mol, ipso) -> bool:
    if ipso is None or not ipso.GetIsAromatic():
        return False
    for nb in ipso.GetNeighbors():
        if not nb.GetIsAromatic():
            continue
        heavy = [x for x in nb.GetNeighbors() if x.GetAtomicNum() > 1 and not x.GetIsAromatic()]
        if heavy:
            return True
    return False


def annotate_reagents(reagents: pd.DataFrame) -> pd.DataFrame:
    """Anade las columnas de descriptores a la tabla de reactivos."""
    rows = []
    for rec in reagents.to_dict("records"):
        try:
            rows.append(reagent_descriptors(rec["smiles"], rec["role"]))
        except Exception as exc:  # reactivo raro: se marca, no se rompe el pipeline
            rows.append({"descriptor_error": str(exc)})
    return pd.concat([reagents.reset_index(drop=True), pd.DataFrame(rows)], axis=1)


def enumerate_reactions(plate_map: pd.DataFrame, reagents: pd.DataFrame) -> pd.DataFrame:
    """Una fila por reaccion con producto esperado, formula y m/z candidatos."""
    smiles_of = dict(zip(reagents["reagent_id"], reagents["smiles"]))
    keys = ["plate_id", "well", "reaction_id"]

    wide = (
        plate_map.pivot_table(
            index=keys, columns="role", values="reagent_id", aggfunc="first"
        )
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
