# Sources and boundaries

This targeted search covers primary work relevant to the experiment. It cannot establish priority. The study does not claim to invent spatial targeting, local release or percolation modeling. The papers below motivated questions and limitations. Their physical measurements were never used to fit the numerical parameters.

## Closest spatial precedent

- Matthew D. Crall and Michael W. Keller (2017). [Targeted Self-Healing by Magnetically Guiding Microcapsules](https://doi.org/10.1021/acsami.7b00459). ACS Applied Materials & Interfaces 9, 6504–6511. The researchers concentrated capsules near an expected fracture location and found more consistent healing than in controls. The forecast in Mender can be wrong or change during a run. The paper does not supply a transition probability for this model.

## Experimental motivation

- A. Pilbáth, T. Szabó, J. Telegdi and L. Nyikos (2012). [SECM study of steel corrosion under scratched microencapsulated epoxy resin](https://doi.org/10.1016/j.porgcoat.2012.06.006). Progress in Organic Coatings 75, 480–485. The study measured local electrochemical responses in scratched coated steel. It supports distinguishing the coating from its substrate and motivates a damage-triggered response.
- S. A. McDonald, S. B. Coban, N. R. Sottos and P. J. Withers (2019). [Tracking capsule activation and crack healing in a microcapsule-based self-healing polymer](https://doi.org/10.1038/s41598-019-54242-7). Scientific Reports 9, 17773. Imaging captured local release around a propagating crack. Mender assumes a sharp trigger at a point and a fixed circular action.
- S. Xu, J. Li, H. Qiu, Y. Xue and J. Yang (2020). [Repeated self-healing of composite coatings with core-shell fibres](https://doi.org/10.1016/j.coco.2020.04.007). Composites Communications 19, 220–225. A different architecture supported repeated same-site scratch repair. Mender treats every discrete site as one-shot.
- V. Montano, W. Vogel, A. Smits, S. van der Zwaag and S. J. Garcia (2021). [From Scratch Closure to Electrolyte Barrier Restoration in Self-Healing Polyurethane Coatings](https://doi.org/10.1021/acsapm.1c00323). ACS Applied Polymer Materials 3, 2802–2812. Visible closure and barrier restoration could diverge, a direct warning against physical performance claims based on the grid.

## Geometry and network precedents

- A. Dementsov and V. Privman (2007). [Percolation modeling of conductance of self-healing composites](https://doi.org/10.1016/j.physa.2007.07.025). Physica A 385, 543–550. Studied local repair in a two-dimensional lattice. Their conductance concerns intact material. The Mender crossing follows damaged cells.
- A. Dementsov and V. Privman (2008). [Three-dimensional percolation modeling of self-healing composites](https://doi.org/10.1103/PhysRevE.78.021104). Physical Review E 78, 021104. Explored competition between nearby repair sites. Mender measures overlapping cell visits explicitly.
- R. Alghamri, M. Jahjouh, K. Alastal and A. Al-Tabbaa (2022). [A geometric study for determining the optimum volume fraction of pre-embedded capsules for self-healing of cracks in a cementitious matrix](https://doi.org/10.1088/2631-8695/ac8c1d). Engineering Research Express 4, 035044. Compared placement methods in three-dimensional geometry. Mender compares fixed stock under a changed location distribution.

The simulation's geometry, parameters and seed sets were chosen for this benchmark. The mention of RimWorld describes the original prompt for the project. No asset, code, measurement or controlled material is drawn from the game.
