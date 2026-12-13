# Connect to private GitHub when authorized

The local branch is main and the release tag is v1.0.0. To connect it later, create an empty **private** GitHub repository named IBD-inflammatory-fibroblasts under the intended owner. Leave GitHub's README, license and .gitignore initialization unchecked. From the local repository root, replace OWNER with the private repository's owner:

```sh
git remote add origin https://github.com/OWNER/IBD-inflammatory-fibroblasts.git
git remote -v
git status --short --branch
```

Only after explicit approval to upload, and after confirming the destination's visibility and reviewing the Git author identity, run:

```sh
git push -u origin main
git push origin v1.0.0
```

The private remote is already configured and main tracks origin/main. The release tag remains local pending authorization. The commands above are retained for setup on another machine and future release.
