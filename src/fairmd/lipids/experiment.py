"""Module for handling experimental data entries in the databank.

This module defines classes to represent different types of experimental datasets,
they inherit from a common abstract base class :class:`Experiment` which implements
internal ``SampleComposition`` class for retrieving sample  composition information.

Two concrete experiment types are implemented: :class:`OPExperiment` for ssNMR order parameter data
and :class:`FFExperiment` for form factor data.
"""

import json
import os
import typing
import warnings
from abc import abstractmethod
from typing import Any, Literal

import numpy as np
import yaml

from fairmd.lipids import FMDL_EXP_PATH
from fairmd.lipids._base import CollectionSingleton, MetadataProvider, SampleComposition
from fairmd.lipids.molecules import Lipid, NonLipid, solubles_set


class ExperimentError(Exception):
    """Experiment-related exception"""


class Experiment(SampleComposition, MetadataProvider):
    """Abstract base class representing an experimental dataset in the databank.

    Implements important methods from :class:`SampleComposition`: :meth:`get_hydration`,
    :meth:`membrane_composition`, and :meth:`solution_composition`. Additionally, defines
    abstract properties for accessing experiment data (:attr:`data`) and metadata.
    """

    _exp_id: str
    _metadata: dict | None = None
    _data: dict | None = None

    def __init__(self, exp_id: str, path: str):
        """
        Initialize the Experiment object.

        :param exp_id: The unique identifier for the experiment.
        :param path: The absolute path to the experiment's directory.
        """
        self._exp_id = exp_id
        self._path = path
        self._populate_meta_data()
        self._initialize_content()

    def _populate_meta_data(self) -> None:
        """Populate metadata from the README.yaml file."""
        self._metadata = {}
        meta_path = os.path.join(self.path, "README.yaml")
        if os.path.isfile(meta_path):
            with open(meta_path) as yaml_file:
                self._metadata = yaml.load(yaml_file, Loader=yaml.FullLoader)
            # remove None entries
            _keys_to_check = list(self._metadata.keys())
            for k in _keys_to_check:
                if self._metadata[k] is None:
                    del self._metadata[k]
        else:
            msg = f"Metadata file (README.yaml) not found for experiment '{self._exp_id}'."
            raise FileNotFoundError(msg)

    @property
    def _stored_metadata(self) -> dict:
        """The README as loaded, compact block included. For use inside the class only."""
        if self._metadata is None:
            self._populate_meta_data()
        return self._metadata

    def __getitem__(self, key: str):
        return self._metadata_item(key)

    def __repr__(self):
        return f"{type(self).__name__}(id='{self.exp_id}')"

    def __eq__(self, other):
        return isinstance(other, type(self)) and self.exp_id == other.exp_id

    def __hash__(self):
        return hash(self.exp_id)

    @property
    def readme(self) -> dict:
        """Provides access to the experiment's metadata (for backward compatibility); same as :attr:`metadata`."""
        return self.metadata

    @property
    def exp_id(self) -> str:
        """The unique identifier of the experiment."""
        return self._exp_id

    @property
    def path(self) -> str:
        """The absolute path to the experiment's directory."""
        return self._path

    @property
    @abstractmethod
    def data(self) -> dict:
        """Provide access to the experiment's data."""

    @abstractmethod
    def verify_data(self) -> None:
        """Verify the integrity and consistency of the experiment's data."""

    @property
    @abstractmethod
    def exptype(self) -> str:
        """The type of the experiment."""

    @property
    @abstractmethod
    def full_hydration(self) -> float:
        """Water molecules per lipid used for the legacy full-hydration sentinel."""

    @classmethod
    def target_folder(cls) -> str:
        """Get target folder name for the experiment type."""
        msg = "This method should be implemented in subclasses."
        raise NotImplementedError(msg)

    @classmethod
    def bioschema_template_dir(cls) -> str:
        """Experiments inherit the template in their type's folder, e.g. ``experiments/OrderParameters``."""
        return os.path.join(FMDL_EXP_PATH, cls.target_folder())

    # Implementation of SampleComposition interface

    def _initialize_content(self) -> None:
        null_concentration_threshold = 1e-7  # 0.1 uM
        self._content = {}
        membrane_composition = self._stored_metadata.get(
            "MEMBRANE_COMPOSITION", self._stored_metadata.get("MOLAR_FRACTIONS", {})
        )
        for k in membrane_composition:
            lip = Lipid(k)
            lip.register_mapping()
            self._content[k] = lip
        solution_composition = self._stored_metadata.get(
            "SOLUTION_COMPOSITION", self._stored_metadata.get("ION_CONCENTRATIONS", {})
        )
        for k, v in solution_composition.items():
            if np.abs(float(v)) < null_concentration_threshold:
                continue
            self._content[k] = NonLipid(k)
        for k in self._stored_metadata.get("COUNTER_IONS", {}):
            if k not in self._content:
                self._content[k] = NonLipid(k)

    def get_hydration(self, basis: typing.Literal["number", "mass"] = "number") -> float:
        if basis == "mass":
            return float(self._stored_metadata["TOTAL_HYDRATION"])
        if basis == "number":
            # TODO: This is a deprecated field. We will remove it completely in future
            if "TOTAL_LIPID_CONCENTRATION" in self._stored_metadata:
                tlc = self._stored_metadata["TOTAL_LIPID_CONCENTRATION"]
                if tlc == "full hydration":
                    warnings.warn(
                        "Legacy 'full hydration' metadata is interpreted as "
                        f"{self.full_hydration} water molecules per lipid.",
                        stacklevel=2,
                    )
                    return self.full_hydration
                return 55.5 / float(tlc)
            water_mass_fraction = float(self._stored_metadata["TOTAL_HYDRATION"]) / 100
            ions_sum_mass_fraction = sum(list(self.solution_composition(basis="mass").values())) / 100
            lipid_weighted_mol_mass = sum(
                fraction * float(self._content[name].metadata["bioschema_properties"]["molecularWeight"])
                for name, fraction in self.membrane_composition(basis="molar").items()
            )
            water_mass = float(solubles_set.get("SOL").metadata["NMRlipids"]["mass"])
            return (
                water_mass_fraction
                * (1 - ions_sum_mass_fraction)
                / (1 - ions_sum_mass_fraction - water_mass_fraction)
                * (lipid_weighted_mol_mass / water_mass)
            )
        msg = "Basis must be 'molar' or 'mass'"
        raise ValueError(msg)

    def membrane_composition(self, basis: typing.Literal["molar", "mass"] = "molar") -> dict[str, float]:
        molar_fractions = self._stored_metadata.get(
            "MEMBRANE_COMPOSITION", self._stored_metadata.get("MOLAR_FRACTIONS", {})
        )
        if basis == "molar":
            return molar_fractions
        if basis == "mass":
            comp: dict[str, float] = {}
            total_mass = 0.0
            for k, v in molar_fractions.items():
                mol: Lipid = self._content[k]
                mw = float(mol.metadata["bioschema_properties"]["molecularWeight"])
                comp[k] = v * mw
                total_mass += comp[k]
            for k in comp:
                comp[k] /= total_mass
            return comp
        msg = "Basis must be 'molar' or 'mass'"
        raise ValueError(msg)

    def solution_composition(self, basis="molar"):
        if basis == "molar":
            concs = {}
            # NOTE: if SOLUTION_COMPOSITION is set, we prioretize it
            if "SOLUTION_COMPOSITION" in self._stored_metadata:
                # use the dilute-solution approximation (1 L ~= 1000 g), so
                for k, v in self._stored_metadata["SOLUTION_COMPOSITION"].items():
                    if k not in self.solubles:
                        continue
                    molar_mass = float(self.solubles[k].metadata["NMRlipids"]["mass"])
                    concs[k] = float(v) * 10 / molar_mass
                return concs
            for k, v in self._stored_metadata.get("ION_CONCENTRATIONS", {}).items():
                if k not in self.solubles:
                    continue
                concs[k] = float(v)
            # NOTE: COUNTER_IONS is deprecated field and requires deprecated TOTAL_LIPID_CONCENTRATION
            for k, v in self._stored_metadata.get("COUNTER_IONS", {}).items():
                if k not in concs:
                    concs[k] = 0.0
                if "TOTAL_LIPID_CONCENTRATION" in self._stored_metadata:
                    _hydration = self._stored_metadata["TOTAL_LIPID_CONCENTRATION"]
                    if _hydration == "full hydration":
                        warnings.warn(
                            "Legacy 'full hydration' metadata is interpreted as "
                            f"{self.full_hydration} water molecules per lipid.",
                            stacklevel=2,
                        )
                        _hydration = self.full_hydration
                    _tlc = 55.5 / float(_hydration)
                    concs[k] = _tlc * self.membrane_composition("molar")[v]
                else:
                    msg = "TOTAL_LIPID_CONCENTRATION is required if deprecated fields are used"
                    raise ValueError(msg)
            return concs
        if basis == "mass":
            # A missing solution composition denotes pure water
            if (
                "SOLUTION_COMPOSITION" not in self._stored_metadata
                and "ION_CONCENTRATIONS" not in self._stored_metadata
            ):
                return {}
            if "SOLUTION_COMPOSITION" in self._stored_metadata:
                return self._stored_metadata["SOLUTION_COMPOSITION"]
            if "ION_CONCENTRATIONS" in self._stored_metadata:
                # use molar metadata and convert to masses using dilute-solution approx
                molar_composition = self.solution_composition(basis="molar")
                mass_composition = {}
                for k, concentration in molar_composition.items():
                    molar_mass = float(self.solubles[k].metadata["NMRlipids"]["mass"])
                    mass_composition[k] = float(concentration) * molar_mass / 10
                return mass_composition
            msg = "ION_CONCENTRATIONS are required if deprecated fields are used"
            raise ValueError(msg)
        msg = "Basis must be 'molar' or 'mass' (not implemented yet)"
        raise ValueError(msg)


class OPExperiment(Experiment):
    """Represents an ssNMR order parameter experiment.

    :attr:`data` provides access to a dictionary where keys are lipid names and values are dictionaries
    mapping atom unique names to their order parameters.

    :meth:`verify_data` checks that all atom unique names in the data correspond to known atoms in the lipid mapping.
    """

    DEFAULT_ERROR = 0.02
    """Default error value to use when it is not provided"""

    @property
    def full_hydration(self) -> float:
        """Water molecules per lipid for legacy full-hydration metadata."""
        return 50

    @property
    def data(self) -> dict:
        if self._data is None:
            self._data = {}
            for fname in os.listdir(self.path):
                if fname.endswith("_OrderParameters.json"):
                    molecule_name = fname.replace("_OrderParameters.json", "")
                    if molecule_name not in self.lipids:
                        msg = f"Data for non-existing molecule {molecule_name} in {self.exp_id}!"
                        raise ExperimentError(msg)
                    fpath = os.path.join(self.path, fname)
                    with open(fpath) as json_file:
                        _tmpdic = json.load(json_file)
                        self._data[molecule_name] = {k: v[0] for k, v in _tmpdic.items()}
            if not self._data:
                msg = f"No order parameter data files found for experiment '{self.exp_id}'."
                raise ExperimentError(msg)
        return self._data

    def verify_data(self) -> None:
        for ln, opdic in self.data.items():
            lipid = self.lipids[ln]
            for uname_pair in opdic:
                if uname_pair.split(" ")[0] not in lipid.mapping_dict:
                    msg = (
                        "Order parameter data contains unknown atom "
                        f"'{uname_pair.split(' ')[0]}' for lipid '{ln}' in experiment '{self.exp_id}'."
                    )
                    raise ExperimentError(msg)

    @property
    def exptype(self) -> str:
        return "OrderParameters"

    @classmethod
    def target_folder(cls) -> str:
        return "OrderParameters"


class FFExperiment(Experiment):
    """Represent a SAXS form-factor experiment.

    :attr:`data` provides access to a table with the first column is Q(A-1),
    second is the intensity, and third is error.

    :meth:`verify_data` is not currently implemented for FF.
    """

    @property
    def full_hydration(self) -> float:
        """Water molecules per lipid corresponding to 98 mass percent water."""
        water_mass = float(solubles_set.get("SOL").metadata["NMRlipids"]["mass"])
        return 0.98 / 0.02 * 700 / water_mass

    @property
    def data(self) -> dict:
        if self._data is None:
            self._data = {}
            for fname in os.listdir(self.path):
                if fname.endswith("_FormFactor.json"):
                    fpath = os.path.join(self.path, fname)
                    with open(fpath) as json_file:
                        self._data = json.load(json_file)
                    break  # Assuming one form factor file per experiment
            if not self._data:
                msg = f"No form factor data file found for experiment '{self.exp_id}'."
                raise ExperimentError(msg)
        return self._data

    def verify_data(self) -> None:
        pass

    @property
    def exptype(self) -> str:
        return "FormFactors"

    @classmethod
    def target_folder(cls) -> str:
        return "FormFactors"


class ExperimentCollection(CollectionSingleton[Experiment]):
    """A collection of experiments."""

    def _test_item_type(self, item: Any) -> bool:
        return isinstance(item, Experiment)

    def _get_item_id(self, item: Experiment) -> str:
        return item.exp_id

    @staticmethod
    def load_from_data(exp_type: Literal["OPExperiment", "FFExperiment"] = "OPExperiment") -> "ExperimentCollection":
        """Load experiment data from the designated directory."""
        exp_types = {
            "OPExperiment": OPExperiment,
            "FFExperiment": FFExperiment,
        }
        if exp_type not in exp_types:
            msg = "..."
            raise ValueError(msg)
        collection = ExperimentCollection()
        for exp_cls in [exp_types[exp_type]]:
            path = os.path.join(FMDL_EXP_PATH, exp_cls.target_folder())
            if not os.path.isdir(path):
                continue
            for subdir, _, files in os.walk(path):
                if "README.yaml" in files:
                    # exp_id is the directory name relative to the exp_type directory
                    exp_id = os.path.relpath(subdir, path)
                    try:
                        exp = exp_cls(exp_id, subdir)
                        collection.add(exp)
                    except FileNotFoundError:
                        # Log this error?
                        pass
        return collection
