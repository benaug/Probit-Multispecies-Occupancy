# Model and sampler details

[Back to the main README](README.md)

We fit the multivariate probit occupancy model of [Tobler et al. (2019)](https://doi.org/10.1002/ecy.2754) using a modified version of the parameter-expanded data augmentation (PXDA) approach of [Dorazio et al. (2025)](https://doi.org/10.1111/2041-210X.70168). We change how the sampler updates occupancy states and latent variables, use proper priors on the identifiable occupancy coefficients and add moves that update the correlations and latent values together.

The default is a partially collapsed Metropolis-within-Gibbs sampler with parameter expansion and interweaving. For each species, it integrates out that species' latent values, proposes its occupancy and detection coefficients together, then proposes the conditional regression slopes that determine its correlations with other species. Each proposal has its own acceptance decision. The sampler redraws the latent values once after both decisions. All options use the [Huang and Wand (2013)](https://www.matt-p-wand.net/publicns/Huang13.pdf) covariance prior.

## Multivariate probit occupancy model

For $S$ species at site $j$ with covariate vector $x_j$, the [NIMBLE model](NimbleModel%20Probit%20MSOcc%20PXDA.R) uses the expanded parameterization

$$
w_j \sim N_S(Bx_j,\Sigma), \qquad
z_{ij} = \mathbf{1}(w_{ij}>0).
$$

Row $i$ of $B$ contains the expanded occupancy coefficients for species $i$, and $\Sigma$ is the residual covariance matrix across species. For observation $h$ at site $j(h)$, the detection model is

$$
y_{ih} \sim \mathrm{Binomial}\big(K_h, z_{i,j(h)}p_{ih}\big),
$$

where $K_h$ is the number of visits sharing the same conditional detection probability $p_{ih}$. Use $K_h=1$ for visit-specific detection covariates.

### Why expand the covariance matrix?

Multiplying a species' latent variable, regression coefficients and residual SD by the same positive constant preserves every occupancy state. Consequently the data cannot identify the residual SDs. We allow those SDs to vary during sampling because it is easier to update an unrestricted covariance matrix than a correlation matrix with its diagonal fixed at one. See [Liu and Wu (1999)](https://doi.org/10.1080/01621459.1999.10473879) for parameter expansion and [Zhang (2020)](https://doi.org/10.1002/sim.8685) for its use in multivariate probit regression.

Let $D$ be diagonal with $D_{ii}=\sqrt{\Sigma_{ii}}$. At each iteration we recover the parameters of interest by rescaling.

$$
\beta = D^{-1} B, \qquad R = D^{-1}\Sigma D^{-1}, \qquad
\psi_{ij} = \Phi(\beta_i^\top x_j).
$$

- `beta.derived` contains the occupancy coefficients $\beta$ on the identifiable probit scale. Use these to predict occupancy.
- `R` contains the correlations between latent occupancy residuals after accounting for covariates. A positive correlation means species tend to occur together more often than expected from their marginal occupancy probabilities. It does not establish a biological interaction.
- `B`, `Sigma` and `w` are on the expanded scale. When assessing mixing, examine the coefficients, probabilities and correlations you plan to report. A slowly mixing expanded scale need not imply a slowly mixing correlation.

## Fitting a model

Open the RStudio project and start with [testscript Probit MSOcc.R](testscript%20Probit%20MSOcc.R). It simulates a community, builds and compiles the model, runs the sampler and compares estimates with the simulated values. You will need `nimble`, `coda`, `mvtnorm`, `truncnorm` and a working C++ compiler (Rtools on Windows). The implementation uses NIMBLE's custom sampler interface ([de Valpine et al., 2017](https://doi.org/10.1080/10618600.2016.1172487)).

**Running the test script interactively.** After compilation, call `Cmcmc$run(0)` once to clear the initial empty sample row. Calling it again resets the chain. Repeat `Cmcmc$run(5000,reset=FALSE)` to append iterations. Through iteration `adapt`, the script reports acceptance rates during adaptation and plots traces of the saved draws. The first subsequent iteration starts fresh diagnostic counts. Posterior densities, correlation estimates and intervals use only draws saved after burn-in. Rerun the diagnostics and plots after each batch. You can change the batch length without recompiling. Use multiples of both thinning intervals to keep draw indices aligned across batches. The example below runs 25,000 iterations in one call.

Source [prepMSOcc.R](prepMSOcc.R) from the project directory. `prepMSOcc()` prepares the data, initial values, constants and sampler controls. Build, configure and compile the model explicitly in your script. For an intercept-only model, supply the species-by-site detection counts `y` and the number of visits `K`.

```r
source("prepMSOcc.R")
burnin <- 5000
setup <- prepMSOcc(y=y,K=K,nburnin=burnin)

#Build the model
Niminits <- setup$Niminits
Nimdata <- setup$Nimdata
constants <- setup$constants
control <- setup$control
Rmodel <- nimbleModel(code=NimModel,constants=constants,data=Nimdata,
                      inits=Niminits)
if(!is.finite(Rmodel$calculate())) stop("Check initial values")

#Set monitors and add the occupancy and detection samplers
if(control$beta.p){
  parameters <- c("beta.derived","p","R")
}else{
  parameters <- c("beta.derived","alpha","R")
}
conf <- configureMCMC(Rmodel,monitors=parameters,nodes=NULL,enableWAIC=FALSE,print=FALSE)
addOccSamplers(conf,control)
addDetSamplers(conf,control)

#Build, compile and run
Rmcmc <- buildMCMC(conf)
Cmodel <- compileNimble(Rmodel)
Cmcmc <- compileNimble(Rmcmc,project=Rmodel)
Cmcmc$run(0)
Cmcmc$run(25000,reset=FALSE)
#Cmodel$calculate() #optional, refresh the joint log probability for inspection
mvSamples <- as.matrix(Cmcmc$mvSamples)[-seq_len(burnin),,drop=FALSE]
colMeans(mvSamples)
```

Use `addDetSamplers()` once to register the detection sampler for the chosen link.

### Checking convergence with four chains

The test script runs one chain so you can inspect the draws as you go. For inference, use the compiled `Cmcmc` from the example above and run four chains with different initial values and seeds. Use this block **in place of the single-chain calls** after compilation. `runMCMC()` resets the sampler for each chain and removes burn-in. There is no need to compile again or discard burn-in a second time.

```r
set.seed(1123)
starts <- vector("list",4)
for(i in 1:4){
  init <- Niminits
  init$B[] <- rnorm(length(init$B),init$B,0.5)
  if(control$beta.p){
    init$p <- runif(control$S,0.1,0.9)
  }else{
    init$alpha[] <- rnorm(length(init$alpha),init$alpha,0.5)
  }
  #Vary the starting correlations and keep w positive at all detections.
  df <- control$S+5
  init$Omega <- rWishart(1,df,Niminits$Omega/df)[,,1]
  flip <- control$seen==0 & matrix(runif(length(init$w)),control$S)<0.2
  init$w[flip] <- -init$w[flip]
  starts[[i]] <- init
}
chains <- runMCMC(Cmcmc,niter=25000,nburnin=burnin,nchains=4,
                  inits=starts,setSeed=1001:1004,progressBar=FALSE)

#Keep the regression parameters and one copy of each off-diagonal correlation.
pars <- gsub(" ","",colnames(chains[[1]]),fixed=TRUE)
pairs <- which(upper.tri(diag(control$S)),arr.ind=TRUE)
idx.R <- paste0("R[",pairs[,1],",",pairs[,2],"]")
idx <- which(!startsWith(pars,"R[") | pars %in% idx.R)
diagnostics <- do.call(rbind,lapply(idx,function(j){
  draws <- do.call(cbind,lapply(chains,function(s){
    s[,j]
  }))
  data.frame(parameter=pars[j],rhat=posterior::rhat(draws),
             bulk=posterior::ess_bulk(draws),tail=posterior::ess_tail(draws))
}))
print(diagnostics)
```

This example uses the `posterior` package. In the sampler validation we checked for rank-normalized $\widehat R<1.01$ and both bulk and tail effective sample sizes of at least 400 per parameter across chains. Inspect traces and investigate missing or poor diagnostics. Increase the run length when needed. Good agreement across chains cannot establish that an algorithm targets the correct posterior.

### One iteration with the test script defaults

The test script registers two NIMBLE samplers. `addOccSamplers()` handles steps 1–6 together. `addDetSamplers()` handles step 7. The example has five species, 250 sites, three occupancy coefficients and two detection coefficients per species.

1. **Update one species at a time.** Integrate out its `w` and `z` conditional on the other species' latent values. First, jointly propose its five identifiable occupancy and detection coefficients. After that Metropolis–Hastings (MH) decision, hold the retained coefficients fixed and propose its conditional regression slopes in a second MH step. Whether the proposals were accepted or rejected, redraw the sign and magnitude of `w` at every site using the retained coefficients and covariance. The next species conditions on the updated covariance and latent values.
2. **Move species together at each site.** Redraw one score at a time along the three leading directions of the current correlation matrix. Several undetected species can change occupancy together. Detected species must remain present.
3. **Draw the expanded occupancy coefficients.** Given the updated `w` and current covariance, sample the entire matrix `B` from its Gaussian full conditional using a rotated design matrix. Recalculate the fitted means and residuals.
4. **Update the covariance.** Propose one species' conditional variance and regression slopes at a time. Correct for the prior on `B` with one MH decision per species. Each accepted row and column enters the next proposal.
5. **Redraw the expanded scales.** Draw the residual scales and Huang–Wand auxiliaries jointly. Rescale the latent values and coefficients so that `beta.derived`, `R` and all occupancy states stay fixed.
6. **Interweave the correlations and latent values.** Make five random-walk proposals per species for its conditional regression slopes. Move its latent values at all sites with each proposal, preserving its identifiable occupancy coefficients and conditional residuals. Each proposal gets an MH decision.
7. **Draw the detection coefficients.** At occupied sites, draw a latent probit variable for each visit, truncated according to detection or nondetection. Draw each species' `alpha` coefficients jointly from their Gaussian full conditional given those variables.

**Why update the coefficients twice?** With few detections, high occupancy and low detection can explain the data about as well as low occupancy and high detection. Step 1 lets the coefficients move between these explanations without conditioning on the species' current occupancy assignments. For example, a proposal that lowers detection can make presence more likely at many sites with no detections. The redraw after the slope proposal carries that change into the latent values. Steps 3 and 7 then sample the coefficients conditional on the updated latent state. With `collapsed=FALSE`, step 1 keeps the species-wise latent redraw and skips both MH proposals.

### Choosing the sampler

Use `prepMSOcc(y,K=K)` to fit the model with the default settings. The first sweep includes one joint coefficient proposal and one conditional slope proposal per species. Later in the iteration, five ordinary interweaving proposals move the slopes and latent values together. The first slope proposal averages over possible occupancy states. The later proposals can be rejected when a proposed latent value crosses zero at a site where the species was detected.

When detection is low or correlations are strong, check the mixing of the coefficients and each correlation separately. A single pair may require a longer chain even when the other parameters mix well.

- Set `collapsed.slopes=FALSE` to retain the joint coefficient proposal alone.
- Set `collapsed=FALSE` for ordinary Gibbs redraws of each species' latent values. This also disables the collapsed slope proposal. The later interweaving sweep is controlled independently.
- Set `pc.w=0` to skip the directional updates. With the default settings we update the first three directions, or both directions if there are only two species.

| Setting | Default | What it controls |
|---|---|---|
| `collapsed` | `TRUE` | Include the joint coefficient proposal. Setting this to `FALSE` skips both collapsed proposals. |
| `collapsed.slopes` | `TRUE` | Defaults to the value of `collapsed`. Propose the conditional regression slopes once per species before restoring its latent values. |
| `slope.scale` | `0.05` | Initial multiplier for the collapsed slopes, tuned separately by species during adaptation toward 30% acceptance. |
| `slope.v.scale` | `0` | Fixed proposal SD for log conditional variance in the collapsed slope step. Zero holds the variance fixed in this step. Positive values require `collapsed.slopes=TRUE`. |
| `sweeps` | `1` | Total sweeps through all species, including the first. |
| `pc.w` | `min(3,S)` | Leading latent directions redrawn per site. Set to zero to skip. |
| `interweave` | `"RW"` | Move conditional regression slopes and latent values together. Use `"none"` to skip. |
| `iw.tries` | `5` | Diagonal random-walk proposals per species per iteration when interweaving is on. |
| `iw.scale` | `0.05` | Initial step multiplier, adapted by species during burn-in toward 30% acceptance. |
| `calc.w` | `FALSE` | Set to `TRUE` to calculate the latent normal log density on every iteration. |

**Gibbs.** For a species with no detections, we calculate the conditional probability of presence given the other species' current latent values and the detection history. We draw the sign and immediately draw the latent value from the corresponding univariate truncated normal. For a detected species, the sign is positive and we still redraw its latent value. This gives a [Gibbs update](NimbleSampler%20Probit%20MSOcc%20Gibbs.R) without an inner multivariate truncated normal simulation.

**Collapsed sweep.** The [first sweep](NimbleSampler%20Probit%20MSOcc%20collapsed.R) makes two MH decisions per species before the Gibbs redraw of its latent values. For the role of MH steps and update order in partially collapsed samplers, see [van Dyk and Jiao (2015)](https://doi.org/10.1080/10618600.2014.930041).

For the coefficient proposal, hold the covariance matrix and the other species' latent values fixed. Propose all its `beta.derived` and `alpha` coefficients together. The conditional probability of presence $r$ comes from the other species' residuals. At a site with detections we use $r$ times the detection likelihood given presence. With no detections we use $1-r+rq$, where $q$ is the probability of missing the species on every visit given presence. The acceptance ratio includes both sets of regression priors.

For the slope proposal, retain the coefficients from the first decision and recompute $r$ under the proposed covariance. Reuse the detection probabilities from the coefficient step. Then draw this species' latent values at all sites from their full conditionals before moving to the next species.

The collapsed sweep passes the updated covariance and precision matrices, latent values, occupancy means and log probabilities of missing each undetected species directly to the remaining occupancy updates. This lets the sampler refresh the NIMBLE model and saved state once, including the detection coefficients and their dependents. For an undetected species we evaluate the smaller normal tail directly and use a log-scale calculation if the probability of its detection history is near underflow.

Each species has separate proposal scales for the coefficients, collapsed slopes and interweaving. During adaptation, each scale targets 30% acceptance. The joint coefficient proposal also updates its covariance every 50 iterations. The test script prints the corresponding acceptance rates as `joint.rate`, `slope.rate` and `iw.rate`. `cov.rate` measures the species-wise covariance update in step 4.

### Covariance and expanded scales

Each iteration updates the covariance one species at a time. Each accepted row and column enters the next species' update. The sampler then redraws the expanded scales and Huang–Wand auxiliaries together, preserving `beta.derived`, `R`, standardized latent values and occupancy states. The test script reports covariance acceptance separately from interweaving and collapsed proposal acceptance.

By default we skip intermediate normal log densities for `w`. The sampler still updates all deterministic nodes, detection likelihoods and saved states needed by logit `RW_block`. Use `calc.w=TRUE` when monitoring `logProb_w` or when another sampler needs that density. With `calc.w=FALSE`, call `Cmodel$calculate()` if you need the full joint log probability at the current state. You can append iterations, extract samples and plot them without this call. See the [density checks](Testing/Algorithm%20checks/check%20density%20cache.R).

### Interweaving

Updating the covariance given $w$ and then $w$ given the covariance can lead to slow mixing when the two are strongly dependent. [Interweaving](NimbleSampler%20Probit%20MSOcc%20interweave.R) adds a move for one species at a time. We change how its latent residuals depend on the other species and move its latent values at all sites accordingly. This can change `R` while keeping `beta.derived` fixed. The general idea of alternating parameterizations within an iteration comes from [Yu and Meng (2011)](https://doi.org/10.1198/jcgs.2011.203main). The conditional regression move used here is described below.

### Directional updates of w

After the species-wise sweep and before the coefficient and covariance updates, the [directional sampler](NimbleFunctions%20Probit%20MSOcc%20directional.R) redraws up to three leading components by default. With two species it uses both directions. Set `pc.w` to any integer from 0 through the number of species.

[Christen, Fox and Santana-Cibrian (2017)](https://doi.org/10.1080/03610918.2015.1053926) studied Gibbs sampling along randomly selected directions for truncated multivariate normals. One of their schemes samples eigenvectors of the precision matrix. We cycle through the leading eigenvectors of the current correlation matrix $R$ in descending order of eigenvalue. Using $R$ makes the choice of directions independent of the expanded residual SDs.

To redraw a latent score, write $w_i=c_i+d_i f$ at a given site, with all other scores held fixed. If $u$ is the chosen unit eigenvector of $R$ with eigenvalue $\lambda$, then $d_i=\sqrt{\Sigma_{ii}\lambda}\,u_i$ and $f$ has a standard normal prior.

[Li, Li and Kang (2026)](https://doi.org/10.5705/ss.202023.0312) derive mixtures of truncated normals for coefficients of a thresholded Gaussian process. In our occupancy model, detections bound the allowable range of $f$. Each undetected species with $d_i\ne 0$ can switch occupancy at $-c_i/d_i$. These thresholds divide the allowable range into intervals with fixed occupancy states. The detection likelihood is constant within each interval.

For each interval, start with its standard normal probability. For each undetected species that is present on that interval, multiply the weight by $q_i$, the probability of missing that species on every visit given presence. We select an interval using these weights, draw a truncated standard normal score and update all species at the site. This allows several undetected species to change occupancy together.

With either setting of `collapsed`, the test script prints `pc.stats` when `pc.w>0`. Each row follows one direction in descending order of eigenvalue at each iteration. The entries average over sites and iterations in the current phase of the chain. The counters restart after adaptation.

| Column | Meaning |
| --- | --- |
| `mean.squared.jump` | Mean squared change in the standardized score $f$. |
| `intervals` | Mean number of intervals considered for the draw. |
| `n.flips` | Mean number of species whose occupancy state changed. |
| `site.changed` | Fraction of site updates in which at least one species changed occupancy state. |

The [directional sampler check](Testing/Algorithm%20checks/check%20directional.R) tests the interval probabilities and latent draws.

### Example with covariates

For covariates, use the following data and setup, then continue from `#Build the model` above.

```r
source("prepMSOcc.R")
source("sim.MSOcc.R")
set.seed(1123)
S <- 10
J <- 250
K <- sample(3:5,J,replace=TRUE)
occ.data <- data.frame(x1=rnorm(J),x2=rnorm(J))
det.data <- data.frame(x3=rnorm(J))
beta <- cbind(qnorm(runif(S,0.2,0.8)),rnorm(S,0,0.5),rnorm(S,0,0.5))
alpha <- cbind(qnorm(runif(S,0.1,0.7)),rnorm(S,0,0.5))
R <- crossprod(rlkj_corr_cholesky(n=1,eta=1,p=S))
data <- sim.MSOcc(J=J,K=K,beta=beta,alpha=alpha,R=R,
                  X.psi=makeX(~x1+x2,occ.data,J),X.p=makeX(~x3,det.data,J))
burnin <- 5000
setup <- prepMSOcc(y=data$capture$y,K=K,occ.formula=~x1+x2,det.formula=~x3,
                   occ.data=occ.data,det.data=det.data,det.link="probit",
                   sd.beta=c(1,2,2),sd.alpha=c(1,2),
                   nburnin=burnin)
rownames(setup$control$X.psi)
rownames(setup$control$X.p)
```

You can leave either formula at `~1`. Factors, interactions and no-intercept formulas use the usual R `model.matrix` conventions. Use at least one column in each design matrix. Center and scale continuous predictors when choosing priors.

### Plotting occupancy and detection across a covariate gradient

Source [plot.MSOcc.R](plot.MSOcc.R) and supply the coefficient draws after burn-in. Use `parameter="psi"` for occupancy or `parameter="p"` for detection on one visit given occupancy. Choose a variable in the original covariate data. The [test script](testscript%20Probit%20MSOcc.R) compares all four methods using the same species and gradient.

```r
source("plot.MSOcc.R")
#Use the test script's burn-in filter for the coefficient draws.
post <- mvSamples[keep,,drop=FALSE]
selected <- c(1,3,5)
psi.plot <- plot.effects(post,setup,parameter="psi",covariate="x1",species=selected,
                         method="conditional",overlay=TRUE)
```

Suppose occupancy depends on elevation (`x1`) and temperature (`x2`). The `method` argument determines what happens to temperature as elevation changes.

| Method | Calculation at each elevation | Interpretation |
| --- | --- | --- |
| `"mean"` (default) | Hold temperature at its sample mean. | Occupancy at one fixed temperature. |
| `"marginal"` | Predict occupancy at every observed temperature and average the probabilities. | Occupancy standardized to the same temperature distribution at each elevation. |
| `"predicted"` | Regress temperature on elevation and predict occupancy at the fitted temperature. | Occupancy at the expected temperature for each elevation. |
| `"conditional"` | Average occupancy over the distribution of temperatures given elevation. | Expected occupancy along the elevation gradient, including local variation in temperature. |

For an adjusted comparison, use `"mean"` or `"marginal"` and check whether the resulting covariate combinations occur in the data. Both can extrapolate when covariates are strongly correlated. With `"predicted"` and `"conditional"`, the curve includes associations through the other covariates. It can slope even when the coefficient of elevation is zero.

**How the covariates are handled**

- `"mean"` uses the first level of a factor and `FALSE` for a logical variable. Set `at=list(x2=0)` to fix a variable under any method. Fixed variables are excluded from averaging and from the regressions on the focal covariate. Setting `at` does not filter the observed rows.
- `"marginal"` keeps all other covariates together in their observed rows. Each site has equal weight for occupancy and each detection data row has equal weight for detection.
- `"predicted"` follows the approach in [Hmsc's constructGradient](https://rdrr.io/cran/Hmsc/man/constructGradient.html). Each remaining numeric predictor gets its own linear regression on the focal covariate. For factors and logical variables, use the most likely class from `nnet::multinom()` along a continuous gradient or the most common class within each focal level.
- `"conditional"` uses the Gaussian calculation below for additive probit models with untransformed numeric predictors and at least three observations. For other formulas or logit detection, it averages predictions over observed rows. A factor or logical focal variable uses all rows at the selected level. A numeric gradient uses the nearest `ceiling(sqrt(nrow(data)))` rows, including ties. Set `neighbors=20` to request this empirical calculation with 20 neighbors even for an additive probit model. The focal variable is set to the requested value in each selected row. Smaller neighborhoods give more local but noisier estimates.

**Gaussian calculation for conditional occupancy or detection**

Let $u$ be the focal value and $Z$ the remaining unfixed covariates. Fit the linear regressions of $Z$ on $u$ once. Assume $Z$ given $u$ is multivariate normal with fitted mean $m(u)$ and constant residual covariance $V$. With $N$ rows and residual matrix $E$, we estimate $V=E^\top E/(N-2)$. The calculation uses the full residual covariance across covariates, which is separate from the species correlation matrix $R$.

For each posterior draw, let $a(u)$ include the intercept, focal term and any fixed terms, and let $b$ contain the coefficients of $Z$. The predicted curve uses $\Phi(a(u)+b^\top m(u))$. The conditional curve integrates over the residual variation in $Z$ analytically.

$$
E[\psi\mid u]=\Phi\left(\frac{a(u)+b^\top m(u)}{\sqrt{1+b^\top Vb}}\right).
$$

The same formula applies to probit detection. If no other covariates vary, all four methods agree. The test script simulates independent, uniform covariates, so the Gaussian assumption is an approximation there.

The function returns the plotted posterior means and pointwise HPD intervals invisibly. Set `prob` to change the default 95% interval. Intervals reflect uncertainty in the occupancy or detection coefficients, treating the covariate regressions and observed rows as fixed. For simulated data, `truth=data$truth$beta` or `truth=data$truth$alpha` applies the same calculation to the generating coefficients. Older calls with `marginal=FALSE` or `marginal=TRUE` still select `"mean"` or `"marginal"`, respectively.

### Data formats

* For counts, `y` is a species-by-site matrix and `K` is the number of visits at each site, or one number for all sites. Use one row per site in `occ.data` and `det.data`.
* For visit-specific detection covariates, `y` has one column per visit. Supply `K=1`, one row per visit in `det.data` and a vector `site` giving the site number for each column. `occ.data` still has one row per site. Number the sites from 1 to J and include at least one observation for each site. Omit visits that were never made.
* You can also group visits with the same covariates into counts. Each column then has its own `K` and `site`. Effort is shared by species. The current code expects complete counts, at least two sites and at least two species.

```r
#two species, three sites, six visits
y <- rbind(c(1,0,0,0,1,1),c(0,0,1,0,0,0))
site <- c(1,1,2,2,2,3)
det.data <- data.frame(temp=c(-1,0,1,-1,0,1))
source("prepMSOcc.R")
burnin <- 5000
setup <- prepMSOcc(y=y,site=site,det.formula=~temp,det.data=det.data,
                   nburnin=burnin)
```

### Detection and priors

Each species has its own regression coefficients. The formulas specify the same set of predictors for all species within a process. Occupancy always uses a probit link. For detection, choose `det.link` independently.

| `det.link` | Detection model and update |
|---|---|
| `"probit"` (default) | Use [Albert and Chib (1993)](https://doi.org/10.1080/01621459.1993.10476321) augmentation at occupied sites, including for intercept-only detection. See [Dorazio and Taylor Rodríguez (2012)](https://doi.org/10.1111/j.2041-210X.2012.00237.x) for probit Gibbs sampling in occupancy models. The old `"auto"` name also selects probit. |
| `"beta"` | For intercept-only detection with `collapsed=FALSE`, update each species' probability directly under a Beta(1,1) prior. Monitor `p` in place of `alpha`. |
| `"logit"` | Use a logistic regression with an adaptive random-walk block update for each species. |

We use independent, zero-mean normal priors on the identifiable occupancy coefficients and on the detection regression coefficients. The default SD is 1 for intercepts and 2 for all covariate effects. With a probit link, a standard normal intercept gives a **uniform prior on the probability at zero covariate values**, since $\Phi(U)$ is uniform when $U$ is standard normal. This applies to `mean.psi` and `mean.p` in the test script. The arithmetic average of probabilities over sites generally has a different prior.

Use `sd.beta` and `sd.alpha` to supply a single SD per regression or a vector in the order of `rownames(setup$control$X.psi)` and `rownames(setup$control$X.p)`. The example uses `c(1,2,2)` and `c(1,2)`. A formula without an intercept gets SD 2 for every coefficient by default. For direct beta detection leave `sd.alpha` at its default.

For $\Sigma$ we use the Huang–Wand hierarchical prior with $\nu=2$ and scale `st=10` by default. This gives each off-diagonal element of $R$ a marginal uniform prior on $(-1,1)$. The correlations must jointly form a valid correlation matrix.

**Simulating versus fitting.** The test script and the covariate example above generate the true `R` from an [LKJ distribution](https://www.sciencedirect.com/science/article/pii/S0047259X09000876) with `eta=1`, which is uniform over valid correlation matrices. With more than two species, individual correlations then concentrate toward zero as the number of species increases. The fitted Huang–Wand prior keeps each individual correlation marginally uniform for every species count. These examples illustrate fitting under a different distribution of true correlations.

### What to monitor

Set `parameters` before calling `configureMCMC()`. The example saves `beta.derived`, the detection parameters (`p` or `alpha`) and the full correlation matrix `R`. Each row of `mvSamples` is one saved draw. Use one triangle of `R` for distinct correlations. To save the latent variables as well, add `"w"` and `"z"` to `parameters`.

Set `nburnin` in `prepMSOcc()` to the number of iterations used for adaptation. Choose the run length in `Cmcmc$run()`. Repeat the call with `reset=FALSE` to append draws without restarting adaptation. Extract the combined samples again and discard burn-in only once.

The example above saves every iteration, so `burnin` counts iterations. In the test script, `adapt` sets the number of adaptation iterations. Set `thin` and `thin2` just before `configureMCMC()` to choose how often to save each set of monitors. By default, `burnin` discards the adaptation period from both sets using their respective thinning intervals.

<details>
<summary>Simulation and initialization</summary>

Set the parameter values and covariates in the test script, call [sim.MSOcc](sim.MSOcc.R) and prepare the model with `prepMSOcc()`. `prepMSOcc()` calls [init.data.MSOcc](init.data.MSOcc.R) once per setup. You can also run the initializer directly. For an intercept-only example with two species, use the following code from the project directory.

```r
source("sim.MSOcc.R")
source("init.data.MSOcc.R")
set.seed(1123)
R <- matrix(c(1,0.6,0.6,1),2)
data <- sim.MSOcc(J=250,K=4,beta=qnorm(c(0.4,0.7)),alpha=qnorm(c(0.3,0.5)),R=R)
nimbuild <- init.data.MSOcc(data=data,st=10)
```

- `beta` gives identifiable occupancy coefficients on the probit scale. `alpha` gives per-visit detection coefficients conditional on presence. Detection uses probit by default or logit with `det.link="logit"`. For covariates, each matrix has species in rows and one column per row of the corresponding design matrix. Use `X.psi` for sites and `X.p` for observations.
- `data$constants` holds the design and effort, `data$capture$y` holds the counts, `data$truth` holds the parameters and latent values, and `data$summaries` holds probabilities and occupancy summaries.
- For observed data, supply `list(constants=list(K=K,site=site,X.psi=X.psi,X.p=X.p,det.link="probit"),capture=list(y=y))`. Omit `site` for one column per site. Omit either design matrix for an intercept only. Initialization uses only these inputs. Optional `inits=list(B=B.init,alpha=alpha.init)` overrides the starting regression coefficients.
- `nimbuild` gives counts, site effort, initial occupancy states and starting values for the stochastic nodes. When using the helper directly with beta detection, set `data$constants$det.link <- "beta"`. This initializes p in place of alpha.
- The fitted model uses the same data-based starts as the test script. Pass `inits=list(B=B.init,alpha=alpha.init)` to override the coefficient starts, or supply `inits=list(p=p.init)` for intercept-only beta detection. Use `setup$Niminits` to inspect or reuse the starting values.

</details>

<details>
<summary>How we update the expanded coefficients and covariance matrix</summary>

The prior on each identifiable coefficient $\beta_{ib}$ implies an expanded coefficient prior with SD `sd.beta[b]*sqrt(Sigma[i,i])`. The [coefficient sampler](NimbleSamplers%20Probit%20MSOcc%20B.R) rotates the scaled design matrix once. Let $L$ be the diagonal matrix of prior SDs, and let $Q$ contain the eigenvectors of $LXX^\top L$. Set $H=Q^\top L$ and $B=TH$. The rows of $HX$ are orthogonal. Each column $b$ of $T$ then has a Gaussian full conditional with precision $\lambda_b\Omega+D^{-2}$, where $\Omega=\Sigma^{-1}$ and $\lambda_b$ is the corresponding eigenvalue. This gives a block Gibbs draw without forming the full covariance matrix of all coefficients.

The [covariance update](NimbleSampler%20Probit%20MSOcc%20interweave.R) holds $W$ and the newly sampled $B$ fixed. Write $T=(W-BX)(W-BX)^\top+4\operatorname{diag}(a)$ and $n=J+S+1$.

For species $i$, hold $C=\Sigma_{-i,-i}$ fixed. With $V=T^{-1}$, propose the conditional variance $v=1/(V_{ii}\chi^2_n)$ and slopes $b$ with mean $-V_{-i,i}/V_{ii}$ and covariance $v(T_{-i,-i})^{-1}$. These are the conditional inverse-Wishart proposals. We reuse one Cholesky factor of $V$ throughout the sweep. The new off-diagonal column is $Cb$ and the new marginal variance is $v+b^\top Cb$. We invert the updated covariance once at the end of the sweep.

[Silva and Ghahramani (2009, Section 3.3.2, Figure 5)](https://jmlr.org/papers/volume10/silva09a/silva09a.pdf#page=15) give a row-by-row Gibbs sampler for an inverse-Wishart distribution with zeros specified by a graph. With no prescribed zeros, their conditional variance and slope draws give our proposal. In our model, the independent priors on the identifiable occupancy coefficients make the prior density of the expanded coefficients $B$ depend on the marginal variances. We therefore accept or reject each proposed row and column in a single MH step using the ratio of prior densities for $B_i$, including the normalizing constants. Only species $i$ enters this ratio because the other marginal variances stay fixed.

For $\nu=2$, conditional on $R$ and the standardized occupancy state, draw $a_i\sim\mathrm{Gamma}(1/2,1/st^2)$ and $h_i\sim\mathrm{Gamma}((S+1)/2,1)$ independently, using rates. In the Wishart representation, the squared column lengths $4a_i\Omega_{ii}$ are independent of the column directions that determine $R$. Set $g_i=\sqrt{2a_i\Omega_{ii}/h_i}$ using the current precision and the new $a_i$. Multiply rows of $W$, $B$, their fitted means and residuals by $g_i$. With $G=\mathrm{diag}(g)$, replace $\Sigma$ by $G\Sigma G$ and $\Omega$ by $G^{-1}\Omega G^{-1}$. This gives $2a_i\Omega_{ii}=h_i$ in the new state.

Run `Rscript "Testing/Algorithm checks/check species covariance.R" compiled` to compare the optimized sweep against explicit submatrix calculations and full coefficient prior densities.

</details>

<details>
<summary>How the interweaving proposals work</summary>

[Murray and Adams (2010, Algorithm 2)](https://papers.nips.cc/paper_files/paper/2010/file/4d5b995358e7798bc7e9d9db83c612a5-Paper.pdf#page=3) propose covariance parameters while holding whitened Gaussian variables fixed, then reconstruct the latent values under the proposed covariance. We apply this idea to one species' conditional regression at a time.

For species $i$, let $b=-\Omega_{-i,i}/\Omega_{ii}$ be the conditional regression slopes, $v=1/\Omega_{ii}$ the conditional variance and $C=\Sigma_{-i,-i}$ the covariance of the predictors. We propose all slopes for species $i$ together, keeping $v$, $C$ and the other species' latent values fixed. The new covariance column is $Cb$ off the diagonal and $v+b^\top Cb$ on the diagonal. We rescale row $i$ of $B$ to keep $\beta_i$ fixed and shift $w$ to preserve the conditional residual at every site. With $v$ fixed, this also preserves the standardized conditional residual.

The diagonal random walk uses independent increments with variance $s^2v/C_{kk}$ for predictor $k$. The proposal is symmetric. The MH ratio includes the changes in the conditional slope prior and the detection likelihood. The change in the prior density of $B$ cancels the Jacobian from rescaling $B$. Only sites where the proposal changes occupancy contribute to the detection likelihood ratio. A proposal that makes a detected species absent is rejected.

**Collapsed slope proposal.** The default sampler makes one MH proposal for the slopes after the joint coefficient decision in step 1. The proposal uses the same conditional regression and diagonal scaling as interweaving. It integrates over $w_i$ at every site. For fixed detection coefficients let $q_j$ be the probability of no detections given presence and $\psi_j(b)$ the conditional occupancy probability given the other species. The log likelihood $\ell(b)$ sums $\log\psi_j(b)$ at detected sites and $\log(1-\psi_j(b)+\psi_j(b)q_j)$ at undetected sites. Detection terms at detected sites cancel. The log MH ratio under the Huang–Wand prior is

$$
\ell(b^\ast)-\ell(b)-\frac{2}{v}\sum_{k\ne i} a_k\left[(b_k^\ast)^2-b_k^2\right].
$$

After both decisions, draw the focal species' latent values once using the retained coefficients and covariance. The next species conditions on these draws. The later interweaving sweep has its own tuning and can be disabled with `interweave="none"`.

**Joint slope and variance option.** A positive `slope.v.scale` adds a random walk in $\log v$ to this same proposal. Keep $C$, $\beta_i$ and $\alpha_i$ fixed. Draw $\delta \sim N(0,s_v^2)$ with fixed SD $s_v$ and set $v^\ast=v\exp(\delta)$. For the slope increments use variance $s_b^2\sqrt{vv^\ast}/C_{kk}$ in both directions. The sampler tunes only $s_b$ during adaptation using the joint acceptance decision.

With $H(b)=a_i+\sum_{k\ne i}a_k b_k^2$, the log MH ratio becomes

$$
\ell(b^\ast,v^\ast)-\ell(b,v)-S\delta-2\left[\frac{H(b^\ast)}{v^\ast}-\frac{H(b)}{v}\right].
$$

The determinant of $\Sigma$ is $v|C|$. The log variance Jacobian changes the coefficient of $\delta$ from $-(S+1)$ to $-S$. Use the retained conditional SD when redrawing the species' latent values. Setting `slope.v.scale=0` leaves the conditional variance fixed during this proposal.

The [collapsed sampler check](Testing/Algorithm%20checks/check%20collapsed.R) compares both proposals with a direct calculation of the likelihood and prior densities.

</details>

## Checking the implementation

Run `Rscript "Testing/Algorithm checks/check defaults.R"` from the project directory to fit a two-species model with the default settings. The [verification guide](Testing/Algorithm%20checks/README.md) describes the other checks and how to run them.

These checks assess the implementation. For inference, [compare independent chains](#checking-convergence-with-four-chains) for the data set you are analyzing.

## Why Dorazio's corrected sampler can still give the wrong answer

The [2026 correction](https://doi.org/10.1111/2041-210X.70246) addresses how the other species inform the probability that an undetected species is present. **The corrected code updates the occupancy states of several species using the same unchanged latent vector.** Reversing the order of species in the loop would leave this problem in place.

### The conditional probability for one species

Suppress the site index. Given the other species' latent values $w_{-i}$ and the model parameters, let $r_i$ be the probability that $w_i$ is positive before using species $i$'s detection history. Let $q_i$ be the probability of missing species $i$ on every visit if it is present. For an all-zero detection history, Bayes' rule gives

$$
\Pr(z_i=1\mid w_{-i},y_i=0)=\frac{r_i q_i}{1-r_i+r_i q_i}.
$$

With $\mu=Bx$ and $\Omega=\Sigma^{-1}$, we compute $r_i=\Phi(m_i/\sqrt{v_i})$ using the conditional normal mean and variance

$$
m_i=\mu_i-\frac{\Omega_{i,-i}}{\Omega_{ii}}(w_{-i}-\mu_{-i}),\qquad
v_i=\frac{1}{\Omega_{ii}}.
$$

### Why partial collapse makes the update order matter

Given the full latent vector $w$, the sign of $w_i$ already determines $z_i$. The Bernoulli probability above comes from **integrating out $w_i$ while conditioning on $w_{-i}$**. This is a partially collapsed update.

[van Dyk and Park (2008)](https://doi.org/10.1198/016214508000000409) explain how to construct a partially collapsed Gibbs sampler that preserves the target distribution. In [Section 3.3 on trimming](https://www.ma.imperial.ac.uk/~dvandyk/Research/08-jasa-pcg.pdf#page=5), they explain why omitting an intermediate draw can change the stationary distribution if a later step conditions on that draw.

In our model, drawing the sign and then drawing the latent value amounts to a single Gibbs update of the pair $(z_i,w_i)$. With the model parameters held fixed, we factor its joint conditional distribution as

$$
p(z_i,w_i\mid w_{-i},y_i)
= \Pr(z_i\mid w_{-i},y_i)\,p(w_i\mid z_i,w_{-i}).
$$

The second factor is a normal distribution truncated to the side of zero selected by $z_i$. Given presence or absence, the detection history adds no information about the magnitude of $w_i$. We complete both draws before another species uses $w_i$.

### What goes wrong with two species

Dorazio's corrected R code [draws the latent vector given the occupancy states](https://github.com/RobertDorazio/MultispeciesOccupancy/blob/d4ed282c85ef04e4670bdb8132c86cfddd9616d6/src/R/MultispeciesOccModel_correctedMCMC.R#L191-L212) and later [loops over the undetected species](https://github.com/RobertDorazio/MultispeciesOccupancy/blob/d4ed282c85ef04e4670bdb8132c86cfddd9616d6/src/R/MultispeciesOccModel_correctedMCMC.R#L290-L330) without changing $w$ inside that loop.

For two undetected species, the difference appears at the second occupancy draw.

| Step | Dorazio's corrected update | Our sequential Gibbs update |
|---|---|---|
| 1 | Draw $z_1$ given $w_2$ and $y_1$. | Draw $z_1$ given $w_2$ and $y_1$. |
| 2 | Draw $z_2$ using the **old** $w_1$ and $y_2$. | Draw $w_1$ given the new $z_1$ and $w_2$. |
| 3 | Redraw the latent vector given both signs in the next iteration. | Draw $z_2$ using the **new** $w_1$ and $y_2$, then draw $w_2$ given $z_2$ and $w_1$. |

Suppose $w_1$ is negative. The first update can draw $z_1=1$. The second update still conditions on the old negative $w_1$, even though the new state requires $w_1>0$. With positive residual correlation, conditioning on that negative value lowers the probability of presence for species 2. The next redraw of $w$ occurs after both occupancy states have already been chosen.

### Why the joint probability changes

Consider one site, one visit, two species, zero occupancy intercepts, unit residual variances, correlation 0.5 and per-species detection probability 0.5. Hold all parameters fixed. Before observing the two nondetections, the probabilities of states `00`, `01`, `10` and `11` are $(1/3,1/6,1/6,1/3)$. Multiplying by the nondetection probabilities $(1,1/2,1/2,1/4)$ and normalizing gives the exact posterior $(4,1,1,1)/7$.

We can see the effect of the update order without running a chain. Suppose we start with a draw from this posterior, including the latent values. Write $g_1(w_2)$ and $g_2(w_1)$ for the two conditional probabilities of presence given the nondetections. If we draw the two signs independently conditional on the original latent vector, the probability that both new signs are positive is $\mathrm{E}[g_1(w_2)g_2(w_1)]$. The posterior probability that both species are present is $\mathrm{E}[z_1g_2(w_1)]$. All expectations here condition on the observations and the fixed model parameters.

Because $\mathrm{E}[z_1\mid w_2]=g_1(w_2)$, the difference between the posterior probability and the probability after this update is

$$
\mathrm{E}[z_1g_2(w_1)]-\mathrm{E}[g_1(w_2)g_2(w_1)]
=\mathrm{E}\left[\mathrm{Cov}\{z_1,g_2(w_1)\mid w_2\}\right].
$$

With positive residual correlation, $g_2(w_1)$ increases with $w_1$. For any fixed $w_2$, both signs of $w_1$ have positive probability, and $z_1=1$ precisely when $w_1>0$. Thus, the conditional covariance is positive. Drawing both signs using the original latent values reduces the joint probability of presence below $1/7$ in one iteration. A transition that preserves the posterior must leave this probability unchanged.

### A separate issue with the prior

The [published coefficient update](https://github.com/RobertDorazio/MultispeciesOccupancy/blob/d4ed282c85ef04e4670bdb8132c86cfddd9616d6/src/R/MultispeciesOccModel_correctedMCMC.R#L216-L234) corresponds to an unbounded flat prior on the expanded occupancy coefficients. **With an unrestricted flat prior on an occupancy intercept and imperfect detection at every visit, the posterior is improper.** For a finite survey, fix the other coefficients and any positive-definite covariance matrix. As that intercept goes to positive infinity the species becomes present at every site with probability approaching one. If detection probabilities are strictly between zero and one, every observed detection history, including all zeros, still has positive probability given presence. The other species can also be present everywhere with positive probability. Thus the observed-data likelihood approaches a strictly positive limit. Its integral over the flat intercept tail is infinite for every such choice of the remaining parameters. A bounded uniform prior has a finite upper limit, so this argument does not apply.

Our proper normal priors address this problem. The fixed-parameter example above involves no estimation of the intercept, so the prior cannot explain the discrepancy in that example.
