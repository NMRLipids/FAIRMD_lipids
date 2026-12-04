Composition strategy and challenges
===================================

Diluted solution approximation
------------------------------

For diluted liposome suspensions, solution composition is more or less straightforward to define
using whatever units. Let's say it is written in the paper:

    We used MLV suspension of ~50 mg/ml in 150 mM NaCl solution.

We can clearly determine both mass hydration and mass concentration by using dilute solution
approximation. The hydration is ``1000/(50+1000) * 100%`` and sodium concentration is around
``25*0.150/1000 * 100%``. The correctness of this assumption depends on how they actually prepare
solutions. If the authors take 1ml of solution and put there 50mg of lipid, then the hydration is
calculated absolutely right whereas given concentration is a bit off. If the authors prepare buffer
by using measuring glass to fill the volume then our sodium mass concentration is a bit off and
authors value is right. The described example is most likely prepared in this way, but we don't know
for sure how these particular solutions were made. Anyway, if we talk about 50mg/ml and diluted
buffer solutions, it mostly doesn't matter and diluted solution approximation works very well.

Counterions in diluted solutions
---------------------------------

    SUV made of POPS:POPC (1:3) in concentration 20 mg/ml were dissolved in 100 mM KCl.
    ...
    We used POPS chloroform solution (Avanti Polar Lipids, A84065).

POPS in this case is a sodium salt. Chloroform flies away when we prepare liposomes. Finally, in the solution, we have:

POPS:Na has mass of 858 g/mol. So, we have ``20g/L = 20/858 mol/L = 23 mM`` of lipid as well as Na+
ions. Finally, we have: 23 mM Na+, (0.05%) 100 mM K+ (0.4%), 100 mM Cl- (0.4%). Very often, people
ignore the number of Na+ in calculation of total ionic strength and it can be done in this
particular case because KCl is dominant. However, if we had 10 mM KCl, this would no longer be the case.

Solution subphase in lipid lamellar phase
-----------------------------------------

When we work with a lipid lamellar phase, the biggest problem is dealing with the hydration. Let's say it is written:

    POPC/water (1:1) was packed into the rotor.

Then we can say, it's 50% mass hydration.

However, if it's an anionic lipid, this will be a different story. Let's take a quote from the paper
(`Melcr et al., 2020 <https://doi.org/10.1021/acs.jctc.9b00824>`_):

    As in our previous work, (34) the sample was prepared by first mixing POPS powder
    (1-palmitoyl-2-oleoyl-sn-glycero-3-phospho-l-serine, purchased from Avanti Polar Lipids as sodium
    salt) with water (lipid/water 60:40 wt%) in an Eppendorf tube. The mixture was repeatedly
    centrifuged and stirred (approximately five to six times) until a homogeneous viscous fluid was
    visually observed.

Here the authors report the total mass hydration as 40%. How do we find the solution concentration?

Let's say we have 1000 g of water, then lipid mass is ``1000*(6/4)  = 1500 g``. This amount of lipid
contains ``1500 g * (23/858) = 40 g`` amount of sodium ions that don't belong to membrane phase. The
mass concentration of Na+ in the solution phase will be ``40 / (40 + 1000) * 100% = 3.8%``. This is
a lot and can never be ignored. That's why we include it into the metadata.

Isotopes
--------

Mass and molar composition interconversion is spoiled by the fact that experiments can use
isotopically labelled atoms. The FAIRMD Lipids project doesn't currently support full accounting of
isotopes. If the study uses deuterated or 13C-enriched chemicals, we should (in principle)
recalculate the concentration for the same imaginary sample, which is made from the same molar
amounts of the same chemicals but with natural isotope abundance.

Let's consider the example:

    DPPC/water (1:1) mixture was packed into the rotor. 16:0 PC-d62 (Avanti 25582-63-2) was used.

The mass hydration is reported to be 50%, which means that we have 1000 g of lipid for 1000 g of
water. DPPC-d62 has MW=796 g/mol whereas natural DPPC has a mass of 734 g/mol, so the same amount of
the naturally isotopic lipid would weigh ``1000 g * 734/796 = 922 g``. Then, the hydration of the
natural-isotope analogue sample is ``1000/(1000+922) * 100% = 52%``. In reality, the hydration
cannot be given with this precision, so it's not a big issue to set the originally reported 50% as
the value.

We ask contributors to give isotope information in the :ref:`REAGENT_SOURCES <reagentsources>`
metadata field.
