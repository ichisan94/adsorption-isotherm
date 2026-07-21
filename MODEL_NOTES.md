# Model coverage and interpretation notes

## Source mapping

The accompanying workflow follows the distinct named model families discussed in:

H. R. Ahmed, "A Comprehensive Review of Forty Adsorption Isotherm Models: An In-depth Analysis of Ten Statistical Error Measures," *Water, Air, & Soil Pollution*, 236, 346 (2025). https://doi.org/10.1007/s11270-025-07982-4

The paper numbers equations (1) through (40), but equation numbers are not a one-to-one list of isotherms. The count includes linearized expressions, separation and energy relations, and derived forms. Harkins-Jura appears twice in the numbered sections. The MATLAB registry contains each distinct named model once.

## Required judgment before reporting

- Henry is intended for dilute regions and does not represent saturation.
- Hill-DeBoer, Fowler-Guggenheim, Kiselev, and Flory-Huggins use fractional surface coverage. Their predictions are obtained through numerical inversion.
- BET is usually limited to an appropriate relative-concentration interval and requires a defensible saturation concentration.
- Fowler-Guggenheim and Dubinin-Radushkevich depend on absolute temperature.
- Polanyi Potential depends on temperature and saturation concentration or solubility.
- Modified Langmuir-Freundlich is described as pH-sensitive in the paper. A single fixed-pH dataset can estimate its curve parameters but cannot quantify pH dependence.
- Four- and five-parameter equations can be weakly identifiable when few observations are available. AICc is undefined when `n <= k + 1`.
- Jovanovic is coded according to the decreasing exponential equation printed in the cited paper. Other publications often use a saturating Jovanovic form, so state the selected convention.
- Sips is coded in its conventional bounded nonlinear form. The printed paper equation contains a denominator sign that can produce a singularity.
- The paper contains several inconsistent symbols. Parameter labels in the code are made unique so results can be exported reliably.

Model ranking is statistical support, not proof of an adsorption mechanism. Check residual patterns, parameter bounds, uncertainty, experimental concentration range, and physical assumptions before selecting a model.
