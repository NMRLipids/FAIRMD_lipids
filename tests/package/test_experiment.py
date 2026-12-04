"""
:module: test_experiment.py

:description: Unittest for the experiment module
"""

import json
import os
import sys

import numpy as np
import pytest
import pytest_check as check
import yaml

pytestmark = [pytest.mark.min, pytest.mark.nodata]


@pytest.fixture
def mock_op_exp_oldmeta(tmpdir) -> str:
    """Fixture for an order parameter experiment using legacy metadata."""
    exp_dir = tmpdir.mkdir("OPExperiment_1")
    readme_content = {
        "MOLAR_FRACTIONS": {"POPC": 0.8, "DPPC": 0.2},
        "TEMPERATURE": 303.15,
        "ION_CONCENTRATIONS": {"CLA": 0.1, "SOD": 0.1},
        "TOTAL_HYDRATION": 42.5,
    }
    with open(exp_dir.join("README.yaml"), "w") as f:
        yaml.dump(readme_content, f)

    data_content = {"M_G1_M M_G1H1_M": [[-0.1, 0.02]], "M_G1_M M_G1H2_M": [[-0.12, 0.02]]}
    with open(exp_dir.join("POPC_OrderParameters.json"), "w") as f:
        json.dump(data_content, f)

    return str(exp_dir)


@pytest.fixture
def mock_op_exp_newmeta(tmpdir) -> str:
    """Fixture for an order parameter experiment using current metadata."""
    exp_dir = tmpdir.mkdir("OPExperiment_newmeta")
    readme_content = {
        "MEMBRANE_COMPOSITION": {"POPC": 0.8, "DPPC": 0.2},
        "TEMPERATURE": 303.15,
        "SOLUTION_COMPOSITION": {"CLA": 0.355, "SOD": 0.23},
        "TOTAL_HYDRATION": 42.5,
    }
    with open(exp_dir.join("README.yaml"), "w") as f:
        yaml.dump(readme_content, f)

    data_content = {"M_G1_M M_G1H1_M": [[-0.1, 0.02]], "M_G1_M M_G1H2_M": [[-0.12, 0.02]]}
    with open(exp_dir.join("POPC_OrderParameters.json"), "w") as f:
        json.dump(data_content, f)

    return str(exp_dir)


@pytest.fixture(params=("mock_op_exp_oldmeta", "mock_op_exp_newmeta"))
def mock_op_exp(request) -> str:
    """Provide each supported experiment metadata format to shared tests."""
    return request.getfixturevalue(request.param)


@pytest.fixture
def mock_op_bad_experiment_path(tmpdir) -> str:
    """Fixture for a mock order parameter experiment path with bad atom names."""
    exp_dir = tmpdir.mkdir("OPExperiment_1")
    readme_content = {
        "MOLAR_FRACTIONS": {"POPC": 1.0},
        "TEMPERATURE": 303.15,
        "ION_CONCENTRATIONS": {"CLA": 0.1},
        "COUNTER_IONS": {"SOD": "POPC"},
    }
    with open(exp_dir.join("README.yaml"), "w") as f:
        yaml.dump(readme_content, f)

    data_content = {"C22 H22": [[-0.1, -0.2]], "C23 H23": [[-0.15, -0.25]]}
    with open(exp_dir.join("POPC_OrderParameters.json"), "w") as f:
        json.dump(data_content, f)

    return str(exp_dir)


@pytest.fixture
def mock_op_exp_legacy_counter_ions(tmpdir) -> str:
    """Fixture for legacy metadata with full hydration and counter-ions."""
    exp_dir = tmpdir.mkdir("OPExperiment_legacy_counter_ions")
    readme_content = {
        "MOLAR_FRACTIONS": {"POPC": 1.0},
        "TEMPERATURE": 303.15,
        "TOTAL_HYDRATION": 42.5,
        "TOTAL_LIPID_CONCENTRATION": "full hydration",
        "COUNTER_IONS": {"SOD": "POPC"},
    }
    with open(exp_dir.join("README.yaml"), "w") as f:
        yaml.dump(readme_content, f)

    return str(exp_dir)


@pytest.fixture
def mock_ff_experiment_path(tmpdir):
    """Fixture for a mock form factor experiment path."""
    exp_dir = tmpdir.mkdir("FFExperiment_1")
    readme_content = {
        "MOLAR_FRACTIONS": {"DPPC": 1.0},
        "TEMPERATURE": 298.15,
    }
    with open(exp_dir.join("README.yaml"), "w") as f:
        yaml.dump(readme_content, f)

    data_content = {"q": [0.1, 0.2, 0.3], "I": [1.0, 0.5, 0.2]}
    with open(exp_dir.join("system_FormFactor.json"), "w") as f:
        json.dump(data_content, f)

    return str(exp_dir)


@pytest.fixture
def mock_missing_readme_path(tmpdir):
    """Fixture for a mock experiment path missing README.yaml."""
    return str(tmpdir.mkdir("Missing_Readme"))


@pytest.fixture
def mock_empty_data_path(tmpdir):
    """Fixture for a mock experiment path with no data files."""
    exp_dir = tmpdir.mkdir("Empty_Data")
    readme_content = {
        "TEMPERATURE": 300.0,
        "MOLAR_FRACTIONS": {"DPPC": 1.0},
    }
    with open(exp_dir.join("README.yaml"), "w") as f:
        yaml.dump(readme_content, f)
    return str(exp_dir)


class TestOPExperiment:
    """Test the OPExperiment class."""

    def test_initialization(self, mock_op_exp):
        """Test successful initialization."""
        from fairmd.lipids.experiment import OPExperiment

        exp = OPExperiment("exp1", mock_op_exp)
        check.equal(exp.exp_id, "exp1")
        check.equal(exp.path, mock_op_exp)
        check.almost_equal(exp.metadata["TEMPERATURE"], 303.15, abs=1e-3)

    def test_data_loading(self, mock_op_exp):
        """Test correct loading of order parameter data."""
        from fairmd.lipids.experiment import OPExperiment

        exp = OPExperiment("exp1", mock_op_exp)
        data = exp.data
        exp.verify_data()
        assert "POPC" in data
        np.testing.assert_allclose(data["POPC"]["M_G1_M M_G1H1_M"], [-0.1, 0.02])

    def test_properties(self, mock_op_exp):
        """Test properties of OPExperiment"""
        from fairmd.lipids.experiment import OPExperiment

        exp = OPExperiment("exp1", mock_op_exp)
        check.equal(exp.exptype, "OrderParameters")
        check.equal(OPExperiment.target_folder(), "OrderParameters")


class TestExperimentBase:
    """Test base Experiment class functionality through a subclass."""

    def test_get_lipids(self, mock_op_exp):
        """Test the get_lipids method."""
        from fairmd.lipids.experiment import OPExperiment

        exp = OPExperiment("exp1", mock_op_exp)
        check.is_in("POPC", exp.lipids)
        check.is_not_in("POPE", exp.lipids)

    def test_get_ions(self, mock_op_exp):
        """Test the get_ions method."""
        from fairmd.lipids.experiment import OPExperiment

        exp = OPExperiment("exp1", mock_op_exp)
        ions = exp.solubles.keys()
        print(exp.content)
        check.is_in("SOD", ions)
        check.is_in("CLA", ions)
        check.is_not_in("POT", ions)

    def test_membrane_composition(self, mock_op_exp):
        """membrane_composition property testing (both bases)"""
        from fairmd.lipids.experiment import OPExperiment

        exp = OPExperiment("exp1", mock_op_exp)
        cmolar = exp.membrane_composition(basis="molar")
        cmass = exp.membrane_composition(basis="mass")
        print(str(cmolar) + "//" + str(cmass), file=sys.stderr)
        check.equal(cmolar.keys(), cmass.keys(), "Molar and mass dicts should have the same keys")
        check.is_true(
            all(isinstance(v, float) for v in cmolar.values()),
            msg="Not all molar fractions are floats",
        )
        check.is_true(
            all(isinstance(v, float) for v in cmass.values()),
            msg="Not all mass fractions are floats",
        )
        check.almost_equal(1, sum(cmass.values()), abs=1e-6, msg="Sum of mass fractions must give 1")
        check.almost_equal(1, sum(cmolar.values()), abs=1e-6, msg="Sum of molar fractions must give 1")
        check.equal(0.8, cmolar["POPC"])
        check.equal(0.2, cmolar["DPPC"])
        popc_m = exp.lipids.get("POPC").metadata["bioschema_properties"]["molecularWeight"] * cmolar["POPC"]
        dppc_m = exp.lipids.get("DPPC").metadata["bioschema_properties"]["molecularWeight"] * cmolar["DPPC"]
        check.equal(popc_m / (popc_m + dppc_m), cmass["POPC"])

    def test_get_hydration_mass(self, mock_op_exp):
        from fairmd.lipids.experiment import OPExperiment

        exp = OPExperiment("exp1", mock_op_exp)

        assert exp.get_hydration(basis="mass") == pytest.approx(42.5)

    def test_get_hydration_number(self, mock_op_exp):
        from fairmd.lipids.experiment import OPExperiment

        exp = OPExperiment("exp1", mock_op_exp)

        exp_hydration = exp.get_hydration()
        exp_hydration_num = exp.get_hydration(basis="number")
        check.almost_equal(exp_hydration, 31, rel=1e-2)
        check.almost_equal(exp_hydration_num, exp_hydration, abs=1e-4)

    @pytest.mark.parametrize(
        ("metadata_fixture", "basis", "expected"),
        [
            ("mock_op_exp_oldmeta", "molar", {"CLA": 0.1, "SOD": 0.1}),
            ("mock_op_exp_oldmeta", "mass", {"CLA": 0.354, "SOD": 0.23}),
            ("mock_op_exp_newmeta", "mass", {"CLA": 0.355, "SOD": 0.23}),
            ("mock_op_exp_newmeta", "molar", {"CLA": 0.1, "SOD": 0.1}),
        ],
    )
    def test_solution_composition(self, request, metadata_fixture, basis, expected):
        """Test solution composition for molar and mass bases."""
        from fairmd.lipids.experiment import OPExperiment

        exp = OPExperiment("exp1", request.getfixturevalue(metadata_fixture))
        composition = exp.solution_composition(basis=basis)

        check.equal(composition.keys(), expected.keys())
        for ion, value in expected.items():
            check.almost_equal(composition[ion], value, rel=1e-2)
        check.is_true(all(isinstance(value, float) for value in composition.values()))

    def test_solution_composition_mass_for_pure_water(self, mock_ff_experiment_path):
        """Pure-water experiments have an empty solution composition."""
        from fairmd.lipids.experiment import FFExperiment

        exp = FFExperiment("exp1", mock_ff_experiment_path)

        assert exp.solution_composition(basis="mass") == {}

    def test_solution_composition_legacy_counter_ions(self, mock_op_exp_legacy_counter_ions):
        """Legacy counter-ion metadata supports the full-hydration sentinel."""
        from fairmd.lipids.experiment import OPExperiment

        exp = OPExperiment("exp1", mock_op_exp_legacy_counter_ions)

        with pytest.warns(UserWarning, match="full hydration"):
            composition = exp.solution_composition()

        assert composition["SOD"] == pytest.approx(55.5 / 50)

        with pytest.warns(UserWarning, match="full hydration"):
            mass_composition = exp.solution_composition(basis="mass")

        assert mass_composition["SOD"] == pytest.approx((55.5 / 50) * 23 / 10)

    def test_get_hydration_legacy_full_hydration_warning(self, mock_op_exp_legacy_counter_ions):
        """Legacy full-hydration metadata emits a warning when read."""
        from fairmd.lipids.experiment import OPExperiment

        exp = OPExperiment("exp1", mock_op_exp_legacy_counter_ions)

        with pytest.warns(UserWarning, match="full hydration"):
            hydration = exp.get_hydration()

        assert hydration == 50

    def test_dunder_methods(self, mock_op_exp):
        """Test __repr__, __eq__, __hash__, and __getitem__."""
        from fairmd.lipids.experiment import OPExperiment

        exp1 = OPExperiment("exp1", mock_op_exp)
        exp2 = OPExperiment("exp1", mock_op_exp)
        exp3 = OPExperiment("exp3", mock_op_exp)

        check.equal(repr(exp1), "OPExperiment(id='exp1')")
        check.equal(exp1, exp2)
        check.not_equal(exp1, exp3)
        check.equal(hash(exp1), hash(exp2))
        check.not_equal(hash(exp1), hash(exp3))
        check.equal(exp1["TEMPERATURE"], 303.15)


class TestBadOPExperiment:
    """Test the OPExperiment class with bad atom names."""

    def test_missing_readme_raises_error(self, mock_missing_readme_path):
        """Test that FileNotFoundError is raised if README.yaml is missing."""
        from fairmd.lipids.experiment import OPExperiment

        with pytest.raises(FileNotFoundError):
            OPExperiment("exp_fail", mock_missing_readme_path)

    def test_bad_atom_names_raise_error(self, mock_op_bad_experiment_path):
        """Test that ExperimentError is raised for bad atom names."""
        from fairmd.lipids.experiment import ExperimentError, OPExperiment

        exp = OPExperiment("exp_bad", mock_op_bad_experiment_path)
        with pytest.raises(ExperimentError):
            exp.verify_data()

    def test_empty_data(self, mock_empty_data_path):
        """Test behavior with no data files."""
        from fairmd.lipids.experiment import ExperimentError, OPExperiment

        exp = OPExperiment("exp_empty", mock_empty_data_path)
        with pytest.raises(ExperimentError):
            _ = exp.data


class TestFFExperiment:
    """Test the FFExperiment class."""

    def test_initialization(self, mock_ff_experiment_path):
        """Test successful initialization."""
        from fairmd.lipids.experiment import FFExperiment

        exp = FFExperiment("exp2", mock_ff_experiment_path)
        assert exp.exp_id == "exp2"
        assert exp.path == mock_ff_experiment_path
        check.almost_equal(exp.metadata["TEMPERATURE"], 298.15, abs=1e-6)

    def test_data_loading(self, mock_ff_experiment_path):
        """Test correct loading of form factor data."""
        from fairmd.lipids.experiment import FFExperiment

        exp = FFExperiment("exp2", mock_ff_experiment_path)
        data = exp.data
        assert "q" in data
        np.testing.assert_allclose(data["I"], [1.0, 0.5, 0.2], atol=1e-5)

    def test_properties(self, mock_ff_experiment_path):
        """Test properties of FFExperiment."""
        from fairmd.lipids.experiment import FFExperiment

        exp = FFExperiment("exp2", mock_ff_experiment_path)
        assert exp.exptype == "FormFactors"
        assert FFExperiment.target_folder() == "FormFactors"

    def test_full_hydration(self, mock_ff_experiment_path):
        """Full hydration corresponds to 98 mass percent water."""
        from fairmd.lipids.experiment import FFExperiment

        exp = FFExperiment("exp2", mock_ff_experiment_path)

        assert exp.full_hydration == pytest.approx(0.98 / 0.02 * 700 / 18)

    def test_empty_data(self, mock_empty_data_path):
        """Test behavior with no data files."""
        from fairmd.lipids.experiment import ExperimentError, FFExperiment

        exp = FFExperiment("exp_empty", mock_empty_data_path)
        with pytest.raises(ExperimentError):
            _ = exp.data


@pytest.fixture
def mock_exp_data_path(tmpdir, monkeypatch):
    """Fixture to create a mock data structure and monkeypatch FMDL_EXP_PATH."""
    mock_root = tmpdir.mkdir("fairmd_data")
    op_path = mock_root.mkdir("OrderParameters").mkdir("exp1")
    ff_path = mock_root.mkdir("FormFactors").mkdir("exp2")

    # Create dummy OP experiment
    with open(op_path.join("README.yaml"), "w") as f:
        yaml.dump(
            {
                "TEMPERATURE": 310.0,
                "MOLAR_FRACTIONS": {"POPE": 1.0},
            },
            f,
        )
    with open(op_path.join("DUMMY_Order_Parameters.json"), "w") as f:
        f.write("{}")

    # Create dummy FF experiment
    with open(ff_path.join("README.yaml"), "w") as f:
        yaml.dump(
            {
                "TEMPERATURE": 290.0,
                "MOLAR_FRACTIONS": {"POPE": 1.0},
            },
            f,
        )
    with open(ff_path.join("system_FormFactor.json"), "w") as f:
        f.write("{}")

    # Monkeypatch the path to point to our mock directory
    monkeypatch.setattr("fairmd.lipids.experiment.FMDL_EXP_PATH", str(mock_root))
    return str(mock_root)


class TestExperimentCollection:
    """Test the ExperimentCollection class."""

    def test_singleton(self):
        """Test that ExperimentCollection is a singleton."""
        from fairmd.lipids.experiment import ExperimentCollection

        c1 = ExperimentCollection()
        c2 = ExperimentCollection()
        assert c1 is c2

    def test_add_and_get(self, mock_op_exp_oldmeta):
        """Test adding and retrieving an experiment."""
        from fairmd.lipids.experiment import ExperimentCollection, OPExperiment

        ExperimentCollection.clear_instance()
        collection = ExperimentCollection()
        exp = OPExperiment("exp1", mock_op_exp_oldmeta)
        collection.add(exp)
        assert collection.get("exp1") == exp
        assert "exp1" in collection

    def test_load_from_data(self, mock_exp_data_path):
        """Test loading experiments from a mock data directory."""
        from fairmd.lipids.experiment import ExperimentCollection, FFExperiment, OPExperiment

        ExperimentCollection.clear_instance()
        collection = ExperimentCollection.load_from_data("OPExperiment")

        # Should load OP experiments by default
        assert len(collection) == 1
        assert "exp1" in collection
        assert isinstance(collection.get("exp1"), OPExperiment)
        assert collection.get("exp1").path == os.path.join(mock_exp_data_path, "OrderParameters", "exp1")

        # Test loading FF experiments
        ExperimentCollection.clear_instance()
        collection = ExperimentCollection()
        # Manually load FF experiments by iterating through types
        ff_path = os.path.join(mock_exp_data_path, FFExperiment.target_folder())
        for exp_id in os.listdir(ff_path):
            exp = FFExperiment(exp_id, os.path.join(ff_path, exp_id))
            collection.add(exp)

        assert len(collection) == 1
        assert "exp2" in collection
        assert isinstance(collection.get("exp2"), FFExperiment)

    def test_load_all_types(self, mock_exp_data_path):
        """Test loading all experiment types into one collection."""
        from fairmd.lipids.experiment import ExperimentCollection, FFExperiment, OPExperiment

        ExperimentCollection.clear_instance()
        collection = ExperimentCollection.load_from_data()  # Loads OP

        # Manually load FF and add to the same collection
        ff_path = os.path.join(mock_exp_data_path, FFExperiment.target_folder())
        for exp_id in os.listdir(ff_path):
            exp_path = os.path.join(ff_path, exp_id)
            if os.path.isdir(exp_path):
                exp = FFExperiment(exp_id, exp_path)
                collection.add(exp)

        assert len(collection) == 2
        assert "exp1" in collection
        assert "exp2" in collection
        assert isinstance(collection.get("exp1"), OPExperiment)
        assert isinstance(collection.get("exp2"), FFExperiment)

    def test_load_invalid_type_raises_error(self):
        """Test that loading an invalid experiment type raises ValueError."""
        from fairmd.lipids.experiment import ExperimentCollection

        ExperimentCollection.clear_instance()
        with pytest.raises(ValueError):
            ExperimentCollection.load_from_data(exp_type="InvalidType")
