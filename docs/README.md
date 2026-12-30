# Building the documentation

Edit [README.md](../README.md) for the main page and [Model-and-sampler.md](../Model-and-sampler.md) for the technical companion. GitHub renders these files directly. The Pages build uses the same files, with the formatting in [style.html](style.html).

## Local preview

From the repository root, run the following command in a terminal with Pandoc on the path. The workflow uses Pandoc 3.7.0.2.

```sh
pandoc lua docs/build.lua
```

Open `docs/_site/index.html` in a browser and follow the technical links to the companion. Rerun the command and refresh the browser after editing. Both pages include their styles and MathML equations. The build does not run any R code. Git ignores the generated directory.

## Species correlations

GitHub displays [the static figure](species-correlations.svg) from the root README. The [Pages filter](pages.lua) replaces that image with the [interactive figure](species-correlations.html) at build time and embeds the SVG for printing and browsers without JavaScript. Keep the image on its own line and the link title as `Interactive occupancy figure`. The build includes both versions in the main HTML page.

Both figures use the bivariate normal distribution with unit marginal variances. The interactive figure integrates the bivariate normal density over the four occupancy regions. For zero probit means, the probability of joint occupancy is $1/4+\arcsin(\rho)/(2\pi)$, which gives the three sets of quadrant probabilities in the SVG.

## Publishing

When ready to publish, select **Settings → Pages → Build and deployment → Source → GitHub Actions** in the repository. The [workflow](../.github/workflows/pages.yml) runs on changes to the documentation on `main`. After the workflow is on GitHub, you can also run **Actions → Publish documentation → Run workflow** on `main`.

The expected site address is [https://benaug.github.io/Probit-Multispecies-Occupancy/](https://benaug.github.io/Probit-Multispecies-Occupancy/). If you use a custom domain, update the formatted documentation link in the root README. Keep its link title so the build can replace it with a link back to the repository.

The local preview links to the working copies of the model and verification scripts. On Pages these links point to the revision used to build the site. Only the two HTML pages are uploaded from `docs/_site/`.
