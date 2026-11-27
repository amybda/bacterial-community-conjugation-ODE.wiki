## Determining Species Number

 The model is initialised for a run using `ode_lotka(n_species)`. The parameter `n_species` is used to determine the number of species in the community, excluding the donor, recipient and transconjugants. Therefore, a value of `n_species = 1` would have 4 species total. The number of species determines how many linked ODE equations need to be solved, with the number of entries in $\mathbf{x}(t)$ and the size of the interaction matrix.

In this model, the recipient species and the transconjugant species are treated as the same - namely, they have the same interactions with other species. As a default, the donor is also the same species as the recipient and transconjugant, with the same interactions as both. However, there is an option to set the donor and recipient to be different species with different interactions. Either way, the donor, recipient and transconjugants can have different susceptibilities to the drug to model the effect of receiving resistance genes via conjugative plasmids.

The starting species density `x0` is a parameter entered as an array with `3 + n_species` entries. Species (including donor and recipient when 'spiked in') are likely not to remain at the starting density, as the system will always try to tend to equilibrium based on the ODEs. This may not reflect real experimental behaviour, where species may remain in stationary phase at the OD they are introduced at.

#### The Crowding Effect
This model also incorporates a term for the crowding effect, which incorporates competition for resources in a closed system, not just the direct interaction effects of species upon each other.
$$m_i = m_{0} + d x_i^\delta, \delta\in(0,\infty)$$
where
- $m_0$ is the initial mortality of the species (if $m_0=0$ then intraspecific competition is 100% density-dependent), given in this model as $0.001$
- $d$ is the density-dependent factor, given as $0.01$
- note that $0 < m_0 + d \\geq 1$
- $\delta$ is the strentgh of the effect of the population density, given as $1$

The crowding effect inhibits the growth of species in the population if the population densities are very high, another factor providing inhibition to population growth in addition to negative interactions between species. This can more closely mimic community growth in a closed system, to further limit carrying capacity. The model allows you to turn this effect off, which you can do in the overall `Run Model` tab, but is generally kept on to more closely follow real-world effects.


## Building the Interaction Matrix

To build the interaction matrix alpha, $\\alpha_{ij}$, we used parameters to determine how the matrix was randomly populated. The matrix can be completely randomly populated based on the parameters using the `randomise_interaction_matrix(*parameters)` function.

The matrix can also be entered manually using two different functions. `enter_custom_interaction_matrix(*parameters)` will make some corrections, such as ensuring the transconjugants have the same parameters as the recipients, ensuring the diagonal has the same self-inhibition rates as entered, and will calculate the growth rate and stability from the values entered. There is also `set_interaction_matrix(alpha, intrinsic_growth)` function which lets you set the interaction matrix and growth rate from entered values and automatically assumes the values are good. This web app does not interact with either of those functions, as that can lead to an unsolvable ODE equation. If you want to be able to play with these functions, please download the files from this GitHub and run in your desired Python environment.

To determine if the ODEs can be solved and the system reaches equilibrium with the randomly generated interaction matrix, the Jacobian is calculated and its eigenvalues are found. The interaction matrix and growth rates calculated and used can be displayed using `display_matrix_used()`. For reproducibility, the interaction matrix and growth rates can be saved to .csv files using `save_interaction_matrix_r()`, which can then be reloaded, using `upload_interaction_matrix_r()`.

### Connectivity
$C\\in[0,1]$ `connectivity`: the connectivity between different species in the community, the fraction of all `n_species` species that a single species interacts with 
- this is set to $0$ if there is no interaction for different species
- if there is an interaction between them, a proportion of entries equal to $C$ in $\alpha_{ij}$ are given values not equal to $0$

### Self-Inhibition & Interaction Strength
$\\sigma$ `sigma`: the standard deviation of the normal distribution that the strength of the interactions between species is drawn from
- the actual value of $\\alpha_{ij}$ given a value between -1 and +1

$s_i$ `self_inhibition`: the self inhibition rate of species $i$, or effect of a species on itself (we assume each species competes to the same extent with members of their own species)
- diagonal entries in the interaction matrix will be set to have the value $−\mathbf{s}$

donors, recipients, and transconjugant parameters
- between the recipients and transconjugants (and typically the donor), the interaction strength will be set to be the same for all entries
- additionally the interaction matrix entries between the recipient and transconjugant (and typically the donor) will be the same as the self-inhibition value
- you also have the choice to constrain the donor, recipient and transconjugant values to reduce variability - it will ensure that community has a roughly greater or equal impact on them than they have on the community

### Proportion of Positive Interactions
$P_m$ `P_m`: proportion of interactions that are positive, for assigning negative and positive interactions
- $P_m=0$: community is purely competitive (all values are less than 0)
- $P_m=0.5$: community contains a mixture of all interaction types
- $P_m=1$: community is purely cooperative (all values are greater than 0)
- these are values taken from a mix of potential interaction types, which are summed up by the $\\alpha_{ij}$ value
    - $P_e$ (+/-): exploitative
    - $P_c$ (-/-): competitive
    - $P_m$ (+/+): cooperation
    - $P_+$ (+/0): commensalism
    - $P_−$ (-/0): ammensalism
    - $P_0$ (0/0): zero interactions
    - where $P_e+P_c+P_m+P_++P_−=1$

### Intrinsic Growth Rate
Once the interaction matrix and species self-interaction is defined, we can then identify the species growth rate, $r_i$:
- we assume the community has a linearly asymptotically stable equilibrium at $x_i \\approx \\text{intrinsic growth} \\in i$, where the default value `intrinsic_growth = 1` $\\pm$ some random noise
- intrinsic growth can also be an array provided with `3 + n_species`, so that each community species has their own growth rate
- the array `steady_state` is the length of the `3 + n_species`, with each of the values being around `intrinsic_growth`, with some random noise around the value
- note that even if different intrinsic growth rates are provided for donor/recipient/transconjugant species, as they have the same interaction matrix parameters, they will have the same calculated $r$ values
- $r$ is then found by a matrix multiplication of $\\alpha$ and `steady_state`
- this introduces a trade-off in growth strategies, with species investing either in their own intrinsic growth rate or growth via cooperation with others, reducing unrealistic explosive behaviour in highly cooperative communities


## Modelling Conjugation

The donor and recipient are inoculated at `t_dr`, which can be any time later than `t = 0`. Both when running with an equilibrium step and when running without one and `t < t_dr`; the donor, recipient and transconjugant values are set to $0$. During this time, the `plasmid_transfer` term $\gamma=0$ also ensures that no conjugation occurs. Afterwards, when `t > t_dr`, the population density for the community calculated by the ODE solver is carried forward, but the donor and recipient values are taken from the `x0` value inputted by the user.

To model conjugation, the system of equations includes a $\gamma$ term for only the recipient and transconjugant species. This float value `plasmid_transfer` is removed from the recipient population density, and is added to the transconjugant population density values. The final number in the transconjugant population is then used to measure the conjugation that has occurred. There are then two methods that can be used to determine plasmid transfer.

### Simple Conjugation

The `simple` method takes `conjugation_rate` $\\Gamma$ and determines the plasmid_transfer rate: $$\\gamma=x_\\text{recipients}[\\Gamma(x_\\text{donors}+x_\\text{transconjugants})]$$

This therefore takes into account the number of donor and transconjugants that can donate the plasmid, and the number of recipients that could recieve it - accounting for physical number of donors which may limit the probability of coming into contact and donating the plasmid.

### Spatial Competition on Conjugation

The second and default method `proportion` also takes into account any other species in the community, and how they may spatially inhibit conjugation. Even if species don't have any interactions with the donor and recipient (set in the interaction matrix), they should still have an effect on conjugation rate due to the competition for space, and the limited ability for the donor to physically contact the recipient if there are high densities of other species in the way. The method takes `conjugation_rate` $\\Gamma$ and determines the `plasmid_transfer` rate:

$$\gamma=x_\text{recipients}[\Gamma(x_\text{donors}+x_\text{transconjugants})]\times\rho\times\frac{1}{\lambda}$$

where $\rho=\text{prop}\_\text{donor + transconjugant} \times \text{prop}\_\text{recipient}$

This method takes the simple `plasmid_transfer` rate and multiplies it by the proportion of cells in the population that can donate the plasmid and the proportion of cells in the population that can receive the plasmid. Therefore, the more cells there are the community, the lower the proportion of donors and recipients, and the less likely they are to come into contact with each other for conjugation, even if there are high numbers of donor and recipient cells. This is similar to the crowding effect, implemented to influence plasmid transfer. This method is modulated by `prop_strength` $\\lambda\\in[0,1]$. The user entered value is then rescaled to the range $\\lambda\\in[\\rho,1]$ to prevent a divide by 0 error and take into account the strength of the effect.


## Drug Perturbation

The overall `drug_effect` is determined by the drug strength $p$ at time $t$, as well as the `susceptibility` $\\epsilon$ of each species to the drug. The `drug_effect` term calculated is subtracted from each species' population density to model the reduced population growth of a species perturbed by a drug.

The effect of drug perturbation on the model is time-dependent, where the drug is introduced to the system at `t_drug` and removed at `drug_recovery`. The strength of the drug $p$ is then set as an array, `drug_time`. The array is set to `0` at `t < t_drug & t > t_drug_recovery` and set to `drug_level` at `t_drug < t < t_drug_recovery`.

At each timepoint `t`, `drug_time` is then indexed and multiplied by the `susceptibility` for each species.

### Drug Strength
The drug strength $p$ is given as a proportion on a scale of $0$ to $1$ to be able to modulate the strength of the perturbation.

### Susceptibility
Each species then can have varying susceptibilities $\\epsilon$ to the drug provided, including the donor, recipient and transconjugant species.