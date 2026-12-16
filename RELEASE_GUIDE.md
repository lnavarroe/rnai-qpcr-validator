# Release guide

Step-by-step instructions to publish **RNAi/qPCR Validator** on GitHub and make it usable by others.
Estimated time: 20–30 minutes for the first release.

## 0. Before you start

You need: a GitHub account, [Git](https://git-scm.com/downloads), R ≥ 4.1, and (optional) the
[GitHub CLI](https://cli.github.com/) (`gh`).

Check the app runs on your computer:

```r
source("install_dependencies.R")
shiny::runApp()
```

Run the tests (about 1 minute):

```r
install.packages("testthat")
testthat::test_dir("tests/testthat")
```

## 1. Personalise the files

Replace the placeholders (`YOUR-GITHUB-USERNAME`, `YOUR NAME`, ORCID, institution) in README, LICENSE,
CITATION.cff and DESCRIPTION:

```bash
Rscript tools/personalize.R <github-username> "<Given Names>" "<Family Name>" <email> <orcid> "<Institution>"
```

Then review `LICENSE` (MIT by default; change it if your institution requires another licence) and the
`authors` section of `CITATION.cff` (add co-authors as needed).

## 2. Create the repository and push

### With the GitHub CLI

```bash
cd rnai-qpcr-validator
git init -b main
git add .
git commit -m "RNAi/qPCR Validator v3.0.0"
gh repo create rnai-qpcr-validator --public --source=. --remote=origin --push \
  --description "Shiny app for RT-qPCR validation of RNAi knockdowns (Livak & Pfaffl)"
```

### With the GitHub website

1. Go to <https://github.com/new>, name it `rnai-qpcr-validator`, choose **Public**, and do **not** add a README, licence or .gitignore (they are already here).
2. Then:

```bash
cd rnai-qpcr-validator
git init -b main
git add .
git commit -m "RNAi/qPCR Validator v3.0.0"
git remote add origin https://github.com/<github-username>/rnai-qpcr-validator.git
git push -u origin main
```

## 3. Check continuous integration

Open the **Actions** tab. The `tests` workflow runs the test suite on Linux (current and previous R),
macOS and Windows and checks that the app starts. The first run takes ~10 minutes while packages install.
When it is green, the badge at the top of the README turns green.

If a job fails, open it, read the failing test, and fix it before releasing.

## 4. Configure the repository page

In the repository **Settings → General**: add a description, website (once deployed, step 7) and topics, e.g.
`qpcr`, `rt-qpcr`, `rnai`, `sirna`, `shiny`, `r`, `bioinformatics`, `gene-expression`.

Optional: **Settings → Branches → Add branch protection rule** for `main`, requiring the `tests` checks to pass
before merging pull requests.

## 5. Create the first release

```bash
git tag -a v3.0.0 -m "RNAi/qPCR Validator v3.0.0"
git push origin v3.0.0
gh release create v3.0.0 --title "RNAi/qPCR Validator v3.0.0" --notes-file CHANGELOG.md
```

or on GitHub: **Releases → Draft a new release → Choose tag `v3.0.0` → Generate release notes / paste the
CHANGELOG entry → Publish**.

Publishing a release also triggers the `docker` workflow, which builds the container image and publishes it as
`ghcr.io/<github-username>/rnai-qpcr-validator:3.0.0` (and `:latest`). After the first run, open
**Packages** on your profile, select the image and set its visibility to **Public** if you want others to pull it.

## 6. Get a DOI (recommended for citation)

1. Sign in at <https://zenodo.org> with GitHub.
2. **Account → GitHub**, find `rnai-qpcr-validator` and switch it **On**.
3. Create a new release (e.g. `v3.0.1`) — Zenodo archives it and mints a DOI. (Releases made before switching
   it on are not archived.)
4. Add the DOI badge to the README and the `doi:` field to `CITATION.cff`.

## 7. Make it available online (choose one or more)

### Users run it from GitHub in their own R (no hosting needed)

```r
shiny::runGitHub("rnai-qpcr-validator", "<github-username>")
```

### shinyapps.io (free tier available)

1. Create an account at <https://www.shinyapps.io>; copy the token command from **Account → Tokens** and run it in R.
2. From the repository root: `source("deploy/deploy_shinyapps.R")`.
3. The app is served at `https://<account>.shinyapps.io/rnai-qpcr-validator/`. Add this URL to the README and the repository website field.

Free accounts have monthly active-hour limits and the app may sleep when idle.

### Posit Connect (institutional server)

`rsconnect::deployApp()` from the repository root after registering your server with `rsconnect::addServer()`,
or use **Publish** in RStudio.

### Shiny Server (your own Linux server)

```bash
sudo su - -c "R -e \"install.packages(c('shiny','bslib','dplyr','tidyr','ggplot2','DT','openxlsx','scales','ragg','svglite','multcomp'), repos='https://cloud.r-project.org')\""
sudo git clone https://github.com/<github-username>/rnai-qpcr-validator.git /srv/shiny-server/rnai-qpcr-validator
# app at http://<server>:3838/rnai-qpcr-validator/
```

### Docker

```bash
docker build -t rnai-qpcr-validator .
docker run --rm -p 3838:3838 rnai-qpcr-validator     # http://localhost:3838
# or, after a release, the published image:
docker run --rm -p 3838:3838 ghcr.io/<github-username>/rnai-qpcr-validator:latest
```

## 8. Releasing updates

1. Make changes on a branch; add tests; update `CHANGELOG.md` under a new version heading.
2. Bump the version in `app.R` (`APP_VERSION`), `DESCRIPTION` and `CITATION.cff` (`version`, `date-released`).
   Use semantic versioning: patch (3.0.1) for fixes, minor (3.1.0) for new features, major (4.0.0) for changes that alter results or the input format.
3. Open a pull request; merge when the tests are green.
4. Tag and release as in step 5 (Zenodo mints a new DOI version automatically; Docker image is rebuilt).
5. Redeploy hosted copies (`source("deploy/deploy_shinyapps.R")`).

## Checklist for each release

- [ ] Tests pass locally and on GitHub Actions
- [ ] Version updated in `app.R`, `DESCRIPTION`, `CITATION.cff`
- [ ] `CHANGELOG.md` updated
- [ ] README screenshots still current (`docs/screenshots/`)
- [ ] Tag pushed and GitHub release published
- [ ] Hosted app redeployed
