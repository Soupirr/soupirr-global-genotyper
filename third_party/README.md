# Third-party tools bundled with the Windows build

The Windows archive published on the Releases page ships third-party
executables so that the application works without any separate installation.
Those tools are **not** covered by this project's MIT licence: each keeps its
own licence, and that licence must travel with the binary.

| Tool | Version shipped | Used for | Upstream | Licence |
|---|---|---|---|---|
| MAFFT | 7.x (`mafft-win`) | multiple sequence alignment | https://mafft.cbrc.jp/alignment/software/ | BSD for the core code (see the `license` file in the distribution; the `extensions` directory has separate terms) |
| FastTree | 2.1.x | approximate maximum-likelihood trees | http://www.microbesonline.org/fasttree/ | see the licence shipped with the binary |
| IQ-TREE | 2.4.0 | maximum-likelihood trees, ModelFinder, bootstrap | https://github.com/iqtree/iqtree2 | GNU GPL v2 |
| MSYS2 runtime (bash, coreutils, awk…) | bundled inside `mafft-win/usr` | required by the MAFFT launcher on Windows | https://www.msys2.org/ | GNU GPL (per component) |

## What the build must do

`tools/` is not tracked in this repository (the binaries are large and are
downloaded from upstream). When assembling a release:

1. download each tool from the upstream link above;
2. **copy the licence file that comes with it** into
   `third_party/<tool>/` — do not repackage a tool without its licence;
3. keep this table in sync (versions change between releases);
4. include `third_party/` and the project `LICENSE` in the published archive.

The releases up to v2.2.3 shipped these binaries with no licence file at all.
That is the one point in this project that is a legal problem rather than a
technical one, and it has to be fixed in the next published archive.

## Citing them

The scientific citations for MAFFT, FastTree and IQ-TREE are listed in the
project `README.md`. Citing a tool and shipping its licence are two different
obligations: the README covers the first, this folder covers the second.
