.. _addnewmol:

Adding new molecule
===================

First, please do not hesitate to ask assistance via
`BilayerData GitHub issues <https://github.com/NMRlipids/BilayerData/issues>`_.

If you are adding data into the databank and your molecule(s) ``YOURMOL`` do not exist,
you need to create a new one by adding a folder :file:`membrane/YOURMOL/` inside
:py:data:`FMDL_MOL_PATH` folder. When contributing to the standard NMRlipids Data
repository, `BilayerData <https://github.com/NMRlipids/BilayerData>`_, you are adding
into :file:`Molecules/membrane` folder.

The folder should contain at least two files: metadata file :file:`metadata.yaml`
(see :ref:`molmetadata_schema`)
and mapping file :file:`yourmol-forcefieldname-mapping.yaml` (this name is arbitrary, but
you should make it clear).

.. code-block:: console

   ./ ├── Simulations/
      ├── experiments/
      ├── lipid_json_buildH/
      ├── Ranking/
      └── Molecules/
          └── membrane/
              └── YOURMOL/
                  ├── mapping-yourmol-forcefield2.yaml
                  └── metadata.yaml

Metadata file creation
~~~~~~~~~~~~~~~~~~~~~~

Please provide metadata about the molecule in a :file:`metadata.yaml` in the same
subfolder of :file:`Molecules/membrane/YOURMOLECULE`. You can find
:ref:`the metadata template <molmetadata_schema>` in
:file:`SchemaValidation/Schema/molecule_template.yaml` inside the package directory.

The recommended workflow is to start from the `InChI
<https://en.wikipedia.org/wiki/International_Chemical_Identifier>`_. You can obtain the
InChI and InChIKey for your molecule via different methods. One possiblity is to use a
PDB snapshot of your trajectory (extracted by GROMACS, VMD, MDAnalysis ...) and to add
connectivty using `RDkit <https://www.rdkit.org/>`_ or `gromologist
<https://gitlab.com/KomBioMol/gromologist>`_ and convert a single molecule to InChI via
`RDkit <https://www.rdkit.org/>`_ or `OpenBabel <https://openbabel.org/index.html>`_. We
use the neutral form of the molecule. Please indicate the charge of the molecule in your
:file:`metadata.yaml` under ``charge:``.

Please ensure that the InChI represents your molecule. The named tools might deliver
imperfect results. Provided your molecule is not fully synthetic or novel, you can
obtain most of the other metadata from the `PubChem API
<https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest>`_ and the `UniChem API
<https://www.ebi.ac.uk/unichem/api/docs>`_ using the InChIKey.

The `AutocompleteMolMetadata workflow
<https://github.com/NMRLipids/BilayerData/actions/workflows/AutocompleteMolMetadata.yml>`_
will add information from these APIs to your PR, as long as you provide an ``InChIKey`` as
a suggestion.

Mapping especially to
LIPID MAPS and SwissLipids might be incomplete in some cases and can be completed
manually.

Mapping file creation
~~~~~~~~~~~~~~~~~~~~~

The easiest way is to take similar already existing mapping file and modify that. If
atoms in a lipid belong to different residues, which is typical situation in Amber force
fields, for example see `here
<https://github.com/NMRLipids/BilayerData/blob/main/Molecules/membrane/POPC/mappingPOPC_AmberLipid.yaml>`_,
add the residue name to ``RESIDUE`` key of each atom in the mapping file. In this case,
give the name of the head group residue in the ``COMPOSITION`` dictionary in
:ref:`the README.yaml file <readmesimu>`.

The mapping file should contain all the atoms of the molecules and should be named
``mapping-YOURMOL-usecase.yaml``. Very often, the usecase is the force field name, however, if the
naming convention is the same between different force fields, you can use more general naming.

.. warning::

   Every atom must be uniquely identifiable by its simulation-specific ``ATOMNAME`` and ``RESIDUE``
   combination. If a molecule is split into several residues, add ``RESINDEX`` to every atom: the
   position of its residue in the molecule, counted from 1 in topology order. This tells apart a
   residue that appears twice (e.g. the two ``OL`` tails of Amber DOPC) and a residue shared with
   another lipid (e.g. ``OL`` in Amber POPE and POPG). Such simulations must be uploaded with a
   topology that contains bonds (e.g. TPR). Otherwise, if a molecule has atoms with identical
   names, we don't accept this molecule and this simulation into the databank.

Specific cases:
- TODO: mapping for UA
