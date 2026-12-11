"""
Test RESINDEX: telling apart atoms that share residue and atom names (Amber lipids).

Two DMPC-like molecules [MY, PC, MY] and one DMPG-like molecule [MY, PG, MY].
The sn-1 C-H bond points along z (S = 1), the sn-2 C-H bond along x (S = -0.5),
except in the DMPG-like molecule, where both point along y (S = -0.5).

NOTE: globally import of fairmd-lipids is **STRICTLY FORBIDDEN** because it
      breaks the substitution of global path folders
"""

import MDAnalysis as mda
import numpy as np
import pytest

pytestmark = [pytest.mark.nodata, pytest.mark.min]

DMPC_MAPPING = {
    "M_G1C3_M": {"ATOMNAME": "C12", "RESIDUE": "MY", "RESINDEX": 1},
    "M_G1C3H1_M": {"ATOMNAME": "H2R", "RESIDUE": "MY", "RESINDEX": 1},
    "M_G3_M": {"ATOMNAME": "C3", "RESIDUE": "PC", "RESINDEX": 2},
    "M_G2C3_M": {"ATOMNAME": "C12", "RESIDUE": "MY", "RESINDEX": 3},
    "M_G2C3H1_M": {"ATOMNAME": "H2R", "RESIDUE": "MY", "RESINDEX": 3},
}


def make_universe(with_bonds: bool = True) -> mda.Universe:
    heads = ["PC", "PC", "PG"]
    resnames = [name for head in heads for name in ("MY", head, "MY")]
    # atoms per residue: MY -> C12, H2R; head -> C3
    names, atom_resindex, positions, bonds = [], [], [], []
    for ires, resname in enumerate(resnames):
        imol, ipos = divmod(ires, 3)
        origin = np.array([10.0 * imol, 3.0 * ipos, 0.0])
        if resname == "MY":
            ch = {0: [0, 0, 1.0], 2: [1.0, 0, 0]}[ipos] if heads[imol] == "PC" else [0, 1.0, 0]
            names += ["C12", "H2R"]
            positions += [origin, origin + ch]
            atom_resindex += [ires, ires]
        else:
            names.append("C3")
            positions.append(origin)
            atom_resindex.append(ires)
    for imol in range(len(heads)):
        c12_sn1, h_sn1, c3, c12_sn2, h_sn2 = range(5 * imol, 5 * imol + 5)
        bonds += [(c12_sn1, h_sn1), (c12_sn1, c3), (c3, c12_sn2), (c12_sn2, h_sn2)]

    u = mda.Universe.empty(len(names), n_residues=len(resnames), atom_resindex=atom_resindex, trajectory=True)
    u.add_TopologyAttr("name", names)
    u.add_TopologyAttr("resname", resnames)
    u.add_TopologyAttr("resid", np.arange(1, len(resnames) + 1))
    u.add_TopologyAttr("masses", [1.008 if name.startswith("H") else 12.011 for name in names])
    if with_bonds:
        u.add_TopologyAttr("bonds", bonds)
    u.atoms.positions = np.array(positions)
    return u


def test_select_molecules_matches_residue_order():
    from fairmd.lipids.molecules import select_molecules

    molecules = select_molecules(DMPC_MAPPING, make_universe())
    assert [list(m.residues.resnames) for m in molecules] == [["MY", "PC", "MY"]] * 2


def test_select_molecules_needs_bonds():
    from fairmd.lipids.molecules import MoleculeMappingError, select_molecules

    with pytest.raises(MoleculeMappingError, match="bonds"):
        select_molecules(DMPC_MAPPING, make_universe(with_bonds=False))


def _no_resindex(mapping: dict) -> None:
    for record in mapping.values():
        del record["RESINDEX"]


def _alias_atom(mapping: dict) -> None:
    mapping["M_G1C3H2_M"] = {**mapping["M_G1C3H1_M"]}


@pytest.mark.parametrize(
    ("change", "error"),
    [(None, None), (_no_resindex, "RESINDEX on every atom"), (_alias_atom, "mapped more than once")],
)
def test_check_mapping_resindex(tmp_path, monkeypatch, change, error):
    import yaml

    from fairmd.lipids.molecules import Lipid, MoleculeMappingError

    mapping = {k: {**v} for k, v in DMPC_MAPPING.items()}
    if change:
        change(mapping)
    (tmp_path / "DMPC").mkdir()
    (tmp_path / "DMPC" / "mapping.yaml").write_text(yaml.safe_dump(mapping))
    (tmp_path / "DMPC" / "metadata.yaml").write_text("{}")
    monkeypatch.setattr(Lipid, "_lipids_dir", str(tmp_path))
    lipid = Lipid("DMPC")
    lipid.register_mapping("mapping.yaml")

    if error is None:
        lipid.check_mapping(make_universe(), "DMPC")
    else:
        with pytest.raises(MoleculeMappingError, match=error):
            lipid.check_mapping(make_universe(), "DMPC")


def test_find_op_separates_tails_and_lipids():
    from fairmd.lipids.analib.databankop import find_OP

    ops = {op.name: op.avg_std_stem[0] for op in find_OP(DMPC_MAPPING, make_universe(), "DMPC")}
    assert ops == pytest.approx({"M_G1C3_M M_G1C3H1_M": 1.0, "M_G2C3_M M_G2C3H1_M": -0.5})


def test_nmrpca_merger_takes_whole_molecules():
    from fairmd.lipids.analib.analyze_nmrpca import Topology

    lipids = Topology(make_universe(), "DMPC", DMPC_MAPPING).run_merger()
    assert [list(lipid.names) for lipid in lipids] == [["C12", "C3", "C12"]] * 2
