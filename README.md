# Multispecies probit occupancy models in NIMBLE

[View formatted documentation](https://benaug.github.io/Probit-Multispecies-Occupancy/ "Formatted documentation") · [Model and sampler details](Model-and-sampler.md)

We are often interested in how frequently two species occur together after accounting for differences in habitat among sites. However, we may seldom detect both species at the same site even when they frequently occur together. For example, suppose that two species occupy 100 of the same sites and the probability of detecting each species on a survey is 0.15. With five surveys per site and independent detections, we would expect to detect each species at about 56 sites and both species at only 31 sites, allowing detections on different surveys. Consequently, we may estimate some of the associations among species much more precisely than others, even when we survey all species at the same sites.

Here, we fit a version of the multivariate probit occupancy model described by [Tobler et al. (2019)](https://doi.org/10.1002/ecy.2754) in NIMBLE ([de Valpine et al. 2017](https://doi.org/10.1080/10618600.2016.1172487)). We use the parameter expansion described by [Dorazio et al. (2025)](https://doi.org/10.1111/2041-210X.70168), with changes to the prior distributions and the [Markov chain Monte Carlo (MCMC) algorithm](#sampling-algorithm). In particular, we update the latent occupancy variables for one species before using them to update the next species. We describe why the order of these updates matters [below](#why-does-the-order-of-the-occupancy-updates-matter).

## Fitting the example

Open the RStudio project or set the working directory to the repository root. The [test script](testscript%20Probit%20MSOcc.R) simulates detections of five species at 250 sites, with three to five surveys per site. We include two site covariates in the occupancy model and one in the detection model. Each species has its own intercepts and covariate effects.

The example requires a C++ compiler (Rtools on Windows). Install the R packages once.

```r
install.packages(c("nimble","coda","mvtnorm","truncnorm"))
```

Run the test script in sections to inspect the simulated data, model specification and posterior samples, or run the entire example with

```r
source("testscript Probit MSOcc.R")
```

The script runs one chain for 5,000 iterations and saves every fifth draw. After discarding the first 2,000 iterations used to adapt the proposals, we have 600 draws in `post` for the regression coefficients and 600 in `post.R` for the correlations. The plots compare the estimates with the values used to simulate the data. For example, to compare the estimated occupancy probabilities of species 1 and 2 across the observed range of `x1`, holding `x2` at zero, use

```r
plot.effects(post,setup,parameter="psi",covariate="x1",species=c(1,2),
             method="mean",at=list(x2=0),overlay=TRUE,truth=data$truth$beta)
```

The dashed lines show the simulated relationships. Omit `truth` when analyzing field data. The [plotting functions](plot.MSOcc.R) also allow us to average over the observed values of the other covariates or over their distribution conditional on the covariate of interest.

## Using your own data

When detection probability is constant among visits to a site, `y[i,j]` is the number of visits on which species `i` was detected at site `j`. For example, a detection history of `1,0,1,0` contributes a count of 2 and a survey effort of 4. Supply `K` as a vector of survey efforts in the same order as the columns of `y`, or as a single value if effort is constant among sites.

Suppose we want to model occupancy as a function of forest cover and elevation and detection as a function of survey duration. For this example, the duration of each survey can vary among sites but is constant within a site. With one row per site in each covariate data frame, the call to [prepMSOcc()](prepMSOcc.R) would be

```r
source("prepMSOcc.R")
burnin <- 5000
setup <- prepMSOcc(y=y,K=K,occ.formula=~forest+elevation,det.formula=~duration,
                   occ.data=occ.data,det.data=det.data,nburnin=burnin)
```

If duration varies among visits to the same site, use one column of zeros and ones in `y` and one row in `det.data` per visit. Set `K=1` and supply `site`, a vector giving the site number for each visit. For example, if we surveyed the first site twice and the second site three times, the first five entries of `site` would be `1,1,2,2,2`. Keep one row per site in `occ.data`.

We assume the occupancy state remains constant during the repeated surveys, there are no false positive detections, and species share the same survey effort. Omit visits that did not occur. The code requires complete observations for at least two species and two sites. Center and scale continuous covariates before calling `prepMSOcc()` if you want to interpret the slopes per standard deviation. Use `~1` for either process without covariates.

Continue at `#Build the model` in the [fitting example](Model-and-sampler.md#fitting-a-model), keeping the `setup` object above. It includes a [four-chain example](Model-and-sampler.md#checking-convergence-with-four-chains) using the `posterior` package. The sections of the test script that compare estimates with known values apply only to simulated data.

## What does the model estimate?

Let $i=1,\ldots,S$ index species and $j=1,\ldots,J$ index sites. We model the occupancy state $z_{ij}$ of species $i$ at site $j$ as

$$
z_{ij} = \mathrm{I}(\boldsymbol\beta_i^{\mathsf T}\mathbf x_j + e_{ij}>0), \tag{1}
$$

where $\mathrm{I}$ is an indicator function, $\mathbf x_j$ is the vector of site covariates including a 1 for the intercept, $\boldsymbol\beta_i$ is the corresponding vector of regression coefficients and $e_{ij}$ is a residual on the probit scale. A value of $z_{ij}=1$ indicates the species is present. We assume the vectors of residuals are independent among sites and

$$
\mathbf e_j \sim \mathrm{Normal}_S(\mathbf{0},\mathbf{R}), \tag{2}
$$

where $\mathbf e_j$ contains the residuals for the $S$ species at site $j$, $\mathbf{0}$ is a vector of zeros and $\mathbf{R}$ is the residual correlation matrix. Because each residual has variance 1, the probability of occupancy is $\psi_{ij}=\Phi(\boldsymbol\beta_i^{\mathsf T}\mathbf x_j)$, where $\Phi$ is the standard normal cumulative distribution function.

For $K_j$ conditionally independent visits with the same probability of detection, we model the number of visits on which species $i$ was detected as

$$
y_{ij}\mid z_{ij} \sim \mathrm{Binomial}(K_j,z_{ij}p_{ij}), \qquad
p_{ij}=\Phi(\boldsymbol\alpha_i^{\mathsf T}\mathbf v_j), \tag{3}
$$

where $p_{ij}$ is the probability of detection on one visit given presence, $\mathbf v_j$ is the vector of detection covariates including a 1 for the intercept and $\boldsymbol\alpha_i$ contains their coefficients. The example uses a probit link for both processes. A logit link is also available for detection.

### Interpreting the samples

| Quantity in NIMBLE | Interpretation |
|---|---|
| `beta.derived` | Species-specific occupancy coefficients in Eq. 1. Use these to predict occupancy. |
| `alpha` | Species-specific detection coefficients in Eq. 3. |
| `R[i,k]` | Residual correlation on the probit scale between species `i` and `k`. Each pair occurs twice in `R`. |
| `w` | Expanded latent variables. The sign of each draw indicates presence or absence. |

For example, a positive residual correlation between two forest species indicates that they occur together more often than expected given their estimated occupancy probabilities. If both species select mature forest and we only measured the proportion of forest cover, variation in forest age among sites could produce this association. Thus, the correlation alone provides insufficient evidence of a species interaction.

### Residual correlation and co-occurrence

Suppose each of two species has a probability of occupancy of 0.5 at a site. If the species occur independently, the probability that both are present is 0.25. If the residual correlation is −0.8 or 0.8, the probability that both are present is approximately 0.10 or 0.40, respectively.

![For residual correlations of −0.8, 0 and 0.8, the probabilities that both species are present are 10.2%, 25.0% and 39.8%, respectively.](docs/species-correlations.svg)

[Explore the effects of the probit means and residual correlation](https://benaug.github.io/Probit-Multispecies-Occupancy/#residual-correlation-and-co-occurrence "Interactive occupancy figure")

The vertical and horizontal lines at zero divide the joint normal distribution into the four possible occupancy states. Both species are present when both latent values are positive (upper right). As the residual correlation increases, both joint presence and joint absence become more likely. The marginal occupancy probabilities remain unchanged.

The residual correlation $R_{ik}$ describes the association between the latent variables for species $i$ and $k$. The correlation between the binary occupancy states also depends on the probit means. For example, when both means are zero and the residual correlation is 0.8, the correlation between the occupancy states is approximately 0.59.

### Prior distributions

We assign independent normal priors with mean 0 and standard deviations of 1 for intercepts and 2 for covariate effects. We use a [proper prior on each occupancy intercept](Model-and-sampler.md#a-separate-issue-with-the-prior) because, with imperfect detection, even a species present at every site could have gone undetected at some of them. Thus, the likelihood approaches a positive limit as the intercept increases without bound, and an unbounded flat prior on the intercept yields an improper posterior.

With a probit link, a standard normal intercept induces a uniform prior on the probability **when all covariates are zero**. The average probability across sites generally has a different prior. The test script centers and scales the continuous covariates.

We use the covariance prior of [Huang and Wand (2013)](https://www.matt-p-wand.net/publicns/Huang13.pdf) with $\nu=2$, so the marginal prior on each correlation is uniform on $(-1,1)$. With three or more species, these correlations are dependent. For example, if each of two species is highly positively correlated with a third species, the range of possible correlations between the first two species is restricted. The [simulation in the test script](testscript%20Probit%20MSOcc.R) draws a correlation matrix uniformly from the set of valid correlation matrices. For five species this gives a different distribution of correlations than the prior used to fit the model.

## Sampling algorithm

Following Dorazio et al. (2025), we multiply the quantity inside the indicator function in Eq. 1 by a positive, species-specific residual standard deviation $\sigma_i$. The expanded latent variable is

$$
w_{ij}=\sigma_i\left(\boldsymbol\beta_i^{\mathsf T}\mathbf x_j+e_{ij}\right). \tag{4}
$$

Multiplying by $\sigma_i$ changes the variance of $w_{ij}$ but leaves its sign, and thus $z_{ij}$, unchanged. This allows us to sample an unrestricted residual covariance matrix $\boldsymbol{\Sigma}$ and recover $\mathbf{R}$ by dividing each covariance by the product of the corresponding standard deviations. Similarly, row $i$ of the expanded coefficient matrix $\mathbf{B}$ is $\sigma_i\boldsymbol\beta_i^{\mathsf T}$, so we divide this row by $\sigma_i$ to obtain `beta.derived`.

The following seven steps comprise one MCMC iteration with the [test script](testscript%20Probit%20MSOcc.R) defaults. We compare these updates with those in the [corrected R code of Dorazio et al.](https://github.com/RobertDorazio/MultispeciesOccupancy/blob/d4ed282c85ef04e4670bdb8132c86cfddd9616d6/src/R/MultispeciesOccModel_correctedMCMC.R#L191-L330).

### 1. Update the coefficients, associations and occupancy states of one species at a time

When few sites have repeat detections, we may have difficulty distinguishing a common species with low detection probability from a rare species with higher detection probability. For example, if we currently classify most sites without detections as unoccupied, these occupancy states provide little support for an increase in occupancy even if we decrease detection probability.

We therefore integrate out the latent values and occupancy states of species $i$ at all sites, conditional on the other species’ latent values. We refer to the following two proposals as collapsed proposals. We first propose its occupancy and detection coefficients, $\boldsymbol\beta_i$ and $\boldsymbol\alpha_i$, jointly. We then propose the slopes relating its expanded residuals to those of the other species, holding the conditional variance fixed. We make a separate Metropolis–Hastings decision for each proposal. This allows the correlations to change without conditioning on which sites we currently consider occupied by species $i$.

At each site we then draw $z_{ij}$ if the species was undetected and set $z_{ij}=1$ otherwise. In either case we immediately draw $w_{ij}$ from the corresponding univariate truncated normal distribution, even if we rejected both proposals. Dorazio et al. update the coefficients separately and use the same set of latent values to update all the occupancy states at a site. In our sampler, the next species conditions on the new latent values of species $i$. We illustrate [why this matters](#why-does-the-order-of-the-occupancy-updates-matter) below.

### 2. Update several species together at each site

If two species are highly positively correlated, the latent value of either species may change very little when we hold the other fixed. Dorazio et al. draw the latent vector at each site conditional on all the occupancy states using an inner Gibbs sampler for a truncated multivariate normal distribution.

We supplement the univariate draws in step 1 with [draws along the leading principal components](Model-and-sampler.md#directional-updates-of-w) of $\mathbf{R}$. At each site we redraw up to three component scores, one at a time. Detected species must remain present, but several undetected species can change occupancy together. For example, two positively correlated species missed on every visit can both change from absent to present in a single draw.

### 3. Draw the expanded occupancy coefficients

Dorazio et al. draw all the elements of $\mathbf{B}$ jointly under a flat prior on the expanded coefficients. We retain a joint normal draw, but our proper priors apply to the identifiable coefficients $\boldsymbol\beta_i$. To reduce computation, we rotate the scaled occupancy design matrix once before running the chain. For example, with five species and three occupancy coefficients per species, we can draw three independent sets of five transformed coefficients and transform them back. This requires factoring three $5 \times 5$ matrices in place of one $15 \times 15$ matrix.

### 4. Update the residual covariance matrix one species at a time

Dorazio et al. draw the entire inverse covariance matrix from a Wishart distribution. Under our priors, changing $\sigma_i$ also changes the prior density of row $i$ of $\mathbf{B}$. Thus, we need to account for this change when updating $\boldsymbol{\Sigma}$ given $\mathbf{B}$.

If we propose a change to the entire covariance matrix, a rejection leaves all the correlations unchanged. We therefore propose the conditional variance and regression slopes of one species at a time, holding the latent values fixed. This changes one row and column of $\boldsymbol{\Sigma}$. We accept or reject each proposal separately, so a rejection for one species leaves the accepted changes for the other species in place.

### 5. Redraw the residual standard deviations and the Huang–Wand auxiliary variables

Dorazio et al. draw the auxiliary variables in the Huang–Wand prior conditional on the current covariance matrix, then draw the inverse covariance matrix conditional on the auxiliary variables. When each of these quantities is highly dependent on the other, the residual standard deviations may change very little from one iteration to the next.

We therefore [redraw the standard deviations and auxiliary variables jointly](Model-and-sampler.md#covariance-and-expanded-scales), conditional on $\mathbf{R}$ and the standardized latent values and coefficients. We rescale $w_{ij}$ and row $i$ of $\mathbf{B}$ accordingly. This allows the expanded scales to change while preserving the occupancy states, occupancy probabilities and correlations.

### 6. Update the correlations and latent values together

As in Dorazio et al., we update the covariance matrix conditional on the latent values in step 4. However, when the latent values and correlations are strongly dependent, both may mix slowly.

We therefore add an [interweaving update](Model-and-sampler.md#interweaving). For each species, we make five random-walk proposals for the conditional regression slopes. In step 1 we integrated over that species’ latent values. Here, we move them with the proposed slopes at every site, keeping the conditional residuals and $\boldsymbol\beta_i$ fixed. Thus, the correlations can change without changing the marginal occupancy probabilities. We reject any proposal that makes a detected species absent.

### 7. Draw the detection coefficients given the updated occupancy states

Dorazio et al. fit a probit regression for each species at each iteration and use the fitted coefficients and their estimated covariance matrix to construct a Metropolis–Hastings proposal. With the default probit link, we draw a latent normal variable for each visit to a site currently occupied by the species. We restrict this variable to positive values for detections and negative values for nondetections.

Given these variables, we draw each species’ detection coefficients jointly from their normal full conditional. This avoids repeatedly fitting a probit regression. The joint proposal in step 1 allows occupancy and detection coefficients to move together when occupancy is uncertain. Steps 3 and 7 give us additional draws conditional on the updated latent variables.

## Checking the fit

To continue the chain in the [test script](testscript%20Probit%20MSOcc.R), repeat `Cmcmc$run(5000,reset=FALSE)` to append iterations, then rerun the summaries and plots. Calling `Cmcmc$run(0)` again resets the chain. For inference, run multiple chains with different starting values. Examine the traces, rank-normalized $\widehat R$, and bulk and tail effective sample sizes for the coefficients and each unique correlation. Some pairs may mix slowly even when most estimates appear stable.

The [sampler settings](Model-and-sampler.md#choosing-the-sampler) control which proposals we make in each iteration. By default, we include both collapsed proposals (`collapsed=TRUE` and `collapsed.slopes=TRUE`) and hold the conditional variance fixed in the slope proposal (`slope.v.scale=0`). The [implementation checks](Testing/Algorithm%20checks/README.md) compare individual updates with direct calculations.

## Why does the order of the occupancy updates matter?

The [2026 correction](https://doi.org/10.1111/2041-210X.70246) describes how the latent values of the other species inform the probability that an undetected species is present. However, in the [corrected R code](https://github.com/RobertDorazio/MultispeciesOccupancy/blob/d4ed282c85ef04e4670bdb8132c86cfddd9616d6/src/R/MultispeciesOccModel_correctedMCMC.R#L290-L330), this probability is calculated for each undetected species using the same set of latent values.

Suppose neither of two species was detected and the latent value of species 1 is negative. If we update species 1 to present, its latent value must now be positive. However, when updating species 2, the code still conditions on the negative value for species 1. We redraw the latent value for species 1 before updating species 2. This is an example of a partially collapsed Gibbs sampler, in which the order of the updates matters because we integrate over a latent variable in some of the updates and condition on it in others ([van Dyk and Park 2008, Section 3.3](https://doi.org/10.1198/016214508000000409)).

There is also a difference between the expressions printed on [p. 1007 of the correction](https://doi.org/10.1111/2041-210X.70246) and the [calculations in the R code](https://github.com/RobertDorazio/MultispeciesOccupancy/blob/d4ed282c85ef04e4670bdb8132c86cfddd9616d6/src/R/MultispeciesOccModel_correctedMCMC.R#L306-L326). The code correctly uses the inverse of the covariance submatrix in the conditional mean and variance and subtracts the quadratic form in the variance. The [two-species example](Model-and-sampler.md#what-goes-wrong-with-two-species) shows why the order still matters when both conditional probabilities are calculated exactly.
