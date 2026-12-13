# Pedigree and Heritability

## Short-tusk vs Long-tusk
I evaluated the narrow-sense heritability (h2) of tusk-type variation within the MTE Asian elephant population. Focusing on males, the dataset comprised 1,948 individuals, categorized into 362 short-tusk and 1,586 long-tusk males. Individuals with missing tusk-type data or unknown regional assignments were excluded from the phenotypic analysis. 
To estimate the model, I accounted for genetic relationships using pedigree information containing 10,377 records (4,775 males, 5,547 females and 55 sexually unidentified individuals). 

The pedigree included individual identifiers as well as maternal and paternal identities, with unknown parentage treated as missing. 
Among the  2,013 identified mothers, 1,291 had at least two offspring, with an average of 2.61 offspring per mother, and 118 fathers were identified after logbook confirmation or related genetic analysis. The maximum pedigree depth spanned three generations. 
MTE’s elephants came from 57 distinct camps throughout Myanmar, with an elephant management policy that includes exchanges between camps and, so enhances gene flow. This type of policy, combined with breeding with wild conspecifics, promotes genetic diversity, with high levels of genetic diversity, no local genetic drift and relatively low inbreeding levels (Fernando et al. 2008, Maurer et al. 2024). 

I estimated heritability using the animal model (Kruuk 2004). Briefly, the animal model utilized pedigree data to estimate additive genetic variance by incorporating all known genealogical relationships. I implemented this approach using a Bayesian framework within the R package ‘MCMCglmm’ (version; Hadfield 2010). 

Tusk type was modeled as a binary categorical trait (1=Short-tusk, 2=Long-tusk). Consequently, I applied a threshold family to account for the discrete nature of the dependent variable (i.e. tusk type) by assuming continuous latent liability (de Villemereuil 2018). The continuous latent liability refers to the assumption that a discrete phenotypic trait is supported by an unobserved continuous variable, called liability. This latter represents an individual’s propensity to express one phenotype rather than another, accordingly its value exceeds a given threshold (de Villemereuil 2018). 

Here, individuals with a liability below the threshold corresponds to short-tusk males while the opposite tends to long-tusk males. Consequently, heritability is estimated on liability scale and not directly on binary scale, due to the continuous variable inferring from observed categories and individuals relationships. The model included an intercept of 1 as a fixed effect and two random effects: an individual additive genetic effect structured by the pedigree relationship matrix and a camps effect. 

In the model, the narrow-sense heritability was calculated as the ratio of additive genetic variance (VA) to total phenotypic variance (VP). VA represents the proportion of phenotypic variation attributable to cumulative allelic effects, which determines a population’s adaptive potential and its capacity to evolve in response to selection (de Villemereuil et al. 2019; Forester et al. 2022; Hoffmann et al. 2017).  The total phenotypic variance, VP comprises the sum of genetic, environmental, and residual variances. The narrow-sense heritability was expressed as follow : 
H2 = VA/VP = VA/VA + Vregions + VR

where VA represents the additive genetic variance, Vregions is the variance associated with camps, and VR is the residual variance fixed at 1. I summarized the posterior distributions using their means, medians, and 95% highest posterior density (HPD) intervals.

Parameter-expanded prior distributions were defined similarly for the additive genetic and regional variance components with V = 1, nu = 1000, alpha.nu = 0, and alpha.V = 1. The residual variance was fixed at 1 using R = list(V =1, fix = 1). The model was executed across three independent Markov chain Monte Carlo (MCMC) chains, each comprising 1,050,000 iterations, with a burn-in period of 50,000 iterations, resulting in 10,000 posterior samples per chain for a total of 30,000 samples. MCMC convergence and sampling efficiency were assessed via trace plots (Fig. S1 - S3), effective sample sizes (ESS; all above 620 for h2), and Gelman-Rubin diagnostics implemented in the ‘coda’ R package (Plummer et al., 2006; Gelman and Rubin, 1992). 
The Gelman-Rubin diagnostics compares between-chain variability to intra-chain variability of each chain and respects the usual criteria of R-hat (potential scale reduction factor)  < 1,01. 

The Bayesian animal model estimated an additive genetic variance of 4.67 [95% HPD: 0.78, 9.49]. The variance associated with geographical regions was 0.79 [95% HPD: 0.15, 1.67]. The median heritability was 0.71, with a mean of 0.69 [95% HPD : 0.51;0.84] (Fig. 1). 

<img width="515" height="470" alt="image" src="https://github.com/Hohugu/Genomic-on-Asian-elephant-Tusk/blob/07.Pedigree-Heritability/S4 – Heritability Density Plot.png" />
**Figure 1**. Posterior density distribution of observed Bayesian models. The vertical dashed and dotted lines represent the observed posterior mean and median heritability, respectively. 


# Supplementary materials

<img width="515" height="470" alt="image" src="https://github.com/Hohugu/Genomic-on-Asian-elephant-Tusk/blob/07.Pedigree-Heritability/S4_SuppFig_S1_trace_density_variances.jpg" />
**Supplementary Figure S1**. MCMC convergence diagnostics for the variance components of the Bayesian threshold animal model. Trace plots (left panels) and marginal posterior density distributions (right panels) of the additive genetic variance (VA) and geographical region variance (Vregions) estimated by the S4 animal model. Three independent MCMC chains were run, with 10,000 posterior samples retained per chain after burn-in and thinning. Blue, orange, and green lines represent chains 1, 2, and 3, respectively. Gelman–Rubin potential scale reduction factors (R-hat), their upper confidence limits, and effective sample sizes (ESS) are displayed for each parameter. ESS values are reported separately for the three chains.


<img width="515" height="470" alt="image" src="https://github.com/Hohugu/Genomic-on-Asian-elephant-Tusk/blob/07.Pedigree-Heritability/S4_SuppFig_S2_trace_density_intercept.jpg" />
**Supplementary Figure S2**. MCMC convergence diagnostics for the intercept and heritability estimates of the Bayesian threshold animal model. Trace plots (left panels) and marginal posterior density distributions (right panels) of the intercept and narrow-sense heritability (h²) estimated on the latent liability scale. The three independent MCMC chains are represented in blue, orange, and green. Each chain contains 10,000 retained posterior samples. Gelman–Rubin R-hat statistics, their upper confidence limits, and chain-specific effective sample sizes (ESS) are provided for each parameter.


<img width="515" height="470" alt="image" src="https://github.com/Hohugu/Genomic-on-Asian-elephant-Tusk/blob/07.Pedigree-Heritability/S4_SuppFig_S3_autocorrelation.jpg" />
**Supplementary Figure S3**. Posterior autocorrelation of the Bayesian threshold animal model parameters. Autocorrelation functions for the additive genetic variance (VA), geographical region variance (Vregions), intercept, and narrow-sense heritability (h²), calculated separately for the three independent MCMC chains. Blue, orange, and green lines represent chains 1, 2, and 3, respectively. Autocorrelation is shown for up to 50 lags, with each lag corresponding to 100 MCMC iterations because posterior samples were retained using a thinning interval of 100.
