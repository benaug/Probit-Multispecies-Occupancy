# Building the documentation

Edit [README.md](../README.md) for the main page and [Model-and-sampler.md](../Model-and-sampler.md) for the technical companion. GitHub renders these files directly. The Pages build uses the same files, with the formatting in [style.html](style.html).

## Local preview

From the repository root, run the following command in a terminal with Pandoc on the path. The workflow uses Pandoc 3.7.0.2.

```sh
pandoc lua docs/build.lua
```

Open `docs/_site/index.html` in a browser and follow the technical links to the companion. Rerun the command and refresh the browser after editing. Both pages include their styles and MathML equations. The build does not run any R code. Git ignores the generated directory.

## Publishing

When ready to publish, select **Settings → Pages → Build and deployment → Source → GitHub Actions** in the repository. The [workflow](../.github/workflows/pages.yml) runs on changes to the documentation on `main`. After the workflow is on GitHub, you can also run **Actions → Publish documentation → Run workflow** on `main`.

The expected site address is [https://benaug.github.io/Probit-Multispecies-Occupancy/](https://benaug.github.io/Probit-Multispecies-Occupancy/). If you use a custom domain, update the formatted documentation link in the root README. Keep its link title so the build can replace it with a link back to the repository.

The local preview links to the working copies of the model and verification scripts. On Pages these links point to the revision used to build the site. Only the two HTML pages are uploaded from `docs/_site/`.
