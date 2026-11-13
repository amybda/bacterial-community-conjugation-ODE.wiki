## ODE‐Based Modelling of Conjugation in a Bacterial Community in Response to Drug Perturbation
The experiment we are working on is to determine the effect of various drugs on the gut microbiome, which then may enable or prevent the spread of antibiotic resistance genes (ARGs). The current theory is that if drugs such as antibiotics successfully peturb the microbiome, if the donor and recipient are resistant, they can overgrow, increasing the odds they would come in contact with each other, allowing conjugation to occur. We also want to understand the influence of spatial structure within the gut - where different species are localised in the gut microbiome - on this phenomenon. While we are currently conducting *in vitro* and *in vivo* mouse experiments, we would also like to develop a model which explores the dynamics of this.

There are multiple different modelling approaches for studying the microbiome ([Kumar, 2019](https://www.nature.com/articles/s41564-019-0491-9#Sec11)). The two most relevant methods are ordinary differential equation (ODE)-based modelling, and agent-based modelling (ABM). Here we will focus on ODE-based modelling. ODE-based modelling has been used to model monocultures or simple co-culture systems (minimal species), using rate equations to measure the change in different variables in time - such as species growth or plasmid transfer. The rate equations can be used to create mass balances (a set of ODEs that can be solved using standard computational solvers). These ODEs allow the simulation of dynamic interactions between species, but they often have to be simplified to reduce the number of variables and parameters.

## [Generalised Lotka-Volterra, gLV (1987)](https://stefanoallesina.github.io/ICTS_2025/ch1.html)

LV models are widely used to describe the time evolution of ecosystems, often in a classical predator-prey LV model (where two competing populations directly affect each other's growth, either positively or negatively) ([Succurro, 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5906705/#s2)). Model parameters, including initial conditions, quantify direct interactions to determine the stability of the system and can be numerically solved. [Gavina *et al.* (2019)](https://www.nature.com/articles/s41598-017-19044-9) incorporated the crowding effect $m$ into a LV model, to add an addition term to further reduce growth in populations with high density, which can better account for bacterial growth in a closed system. [Stein *et al.* (2013)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3861043/#s4) implemented an expansion of the gLV model, which includes a term to model susceptibility, $\epsilon$, to an external perturbation such as a drug $p(t)$.

To construct this programme, we used code from Laura de Nies (Stracy Lab), in combination with information from Coyte's papers:
- [The ecology of the microbiome: Networks, competition, and stability (2015)](https://www.science.org/doi/full/10.1126/science.aad2602#abstract)
- [Horizontal gene transfer and ecological interactions jointly control microbiome stability (2022)](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3001847#sec008)

The equation used here to model growth is:
$$\frac{dx_i(t)}{dt} = x_i(t) \left(r_i \sum_j \alpha_{ij}x_j(t) + - m_i \epsilon_i p(t) \right) + \gamma$$ 
where:
- $\frac{dx_i(t)}{dt}$ is the change in population density for species $i$ between time $t$ and $t+1$
- $x_i(t)$ is the population density of species $i$ at time $t$
- $r_i$ is the intrinsic growth rates (or death rates when negative) measuring the growth/decline of population $i$ when growing alone at low density
- $\mathbf{\alpha}$ is an $n \times n$ matrix of interaction coefficients, with self-inhibition (or growth) vector $\mathbf{s}(x)$ as the diagonal matrix
- $m_i$ is the crowding effect rate for species $i$
- $\epsilon_i$ is the susceptibility of species $i$ to the perturbation (in this case the antibiotic)
- $p$ is the overall strength of the perturbation introduced
- $\gamma$ is the term considering plasmid transfer, and how that affects the population (ie. changing some cells from recipients to transconjugants)