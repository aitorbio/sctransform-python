# Open questions: SCTransform v2 port

Decisions for the project owner, then facts that remain unverified. **Status on 2026-12-17:** Q1, Q2, Q3 and Q10 decided. The others stand as recommendations; Q8 has new evidence.

## 1. Decisions

| # | Question | Blocks | Recommendation |
|---|---|---|---|
| Q1 | Which estimator is the reference, and how do we run it? | Step 8, all end-to-end comparisons | `glmGamPoi_offset`, in a new isolated R library |
| Q2 | Which dataset is the reference? | Every R comparison | One small synthetic matrix and one real public matrix |
| Q3 | Must Python reproduce R's random draws? | Step 9 | No; accept R's cells and genes as input |
| Q4 | Which corrected counts? | Step 4 | The Seurat default, with the variance floor |
| Q5 | Reproduce the block-dependent intercept? | Step 8 | Yes, with the block size documented |
| Q6 | Reproduce R's loose bandwidth search? | Step 6 | Yes |
| Q7 | Use a metadata column named `log_umi` instead of the counts? | Step 1 | No; make depth an explicit argument |
| Q8 | Reproduce the single-gene defect? It affects the default E18 run | Steps 8 and 10 | Yes, clearly marked, and report it upstream |
| Q9 | Which matrix orientation and output layout? | Step 11 | Cells × genes in public, AnnData style; genes × cells inside |
| Q10 | Which Python environment and licence? | First implementation milestone | Dedicated environment; GPL-3 |
| Q11 | Which optional paths are in scope? | Step 12 | None in the first release except, possibly, `vars.to.regress` |

### Q1. Reference estimator

**Decided 2026-12-17: option A.** The library is built and described in the [environment manifest](../r_reference/environment_manifest.md#11-reference-library).

At the time of the audit, no installed R could run v2 with glmGamPoi. Without it, sctransform uses `MASS::glm.nb` with only a message, and the two give different θ values: on 500 synthetic genes, glmGamPoi set 20 to infinity and the fallback none.

| Option | For | Against |
|---|---|---|
| **A. glmGamPoi in a new, separate library (recommended)** | Method recommended by the authors; existing R library untouched | Needs your approval to install glmGamPoi 1.22.0 and its dependencies |
| B. Native fallback as reference | Works today | Not the recommended method, and slower |
| C. Support both | Covers both kinds of user | Doubles the estimation and validation work |

### Q2. Reference data

**Decided 2026-12-17:** the 10x E18 mouse brain 5k Multiome matrix, [described here](../r_reference/environment_manifest.md#chosen-real-matrix), plus one small synthetic matrix. Approved details, implemented in the [export script](../r_reference/r/README.md):

- use the Gene Expression rows only, with Ensembl IDs;
- keep all 4,878 nuclei, so that extreme depths are tested too;
- run the defaults, plus one run with `ncells = 2000`, because the defaults sample no cells here;
- add one small synthetic matrix for fast tests;
- keep the 89 MB file out of Git, and record its source and checksum.

Background from the audit:

Raw matrices are available outside this repository, but no approved reference exists. The earlier SCTransform result on this machine used the fallback estimator and lacks the full model, so it should not be adopted. Public data could be committed or fetched by script; its size and licence need checking first.

### Q3. Random draws

**Decided 2026-12-17: no.** Python takes R's selected cells and genes as input for comparisons.

An exact match needs R's generator, its rejection sampling, its weighted sampler and that sampler's sort order. Accepting R's selections as input gives the same evidence about the statistics at far lower cost. The consequence: the same seed will **not** give the same cells and genes in R and Python, and results will differ slightly whenever sampling occurs.

### Q4. Corrected counts

Seurat's default applies the variance floor when computing residuals for correction; `correct_counts()`, used with `conserve.memory = TRUE`, does not. On synthetic data 2.9% of non-zero values differed. The paper describes rounding down, while both functions round to nearest. The floor also removes many single counts of very rare genes ([methodology, section 11](methodology.md#11-corrected-umi-counts)), so matching Seurat means accepting that.

### Q5. Block-dependent intercept

glmGamPoi's final intercept uses a dispersion trend over the genes in the same call, so it depends on `bin_size` and on parallel workers. The effect was at most 0.0022 on synthetic data. Reference runs should use one worker and the default block size of 500.

### Q6. Bandwidth search

`bw.SJ` stops at a coarse tolerance and, above 500 points, works on binned distances. A more accurate solver would be numerically better but would not match R. Reproducing R's binning and search steps keeps regularisation comparable.

### Q7. Cell depth from metadata

Seurat passes all metadata to `vst()`, which uses an existing `log_umi` column without checking it. This looks like an accident of the interface, but it can change results for users who have such a column.

### Q8. Single-gene defect

See the [implementation map](implementation_map.md#8-defects-in-the-reference). It matters only when exactly one gene meets the condition, and **that happens in the default E18 run** (gene Zfp931, ENSMUSG00000078861). Comparing that run with a copy of sctransform patched in memory:

| Result | Effect of the defect |
|---|---|
| Finite final θ | up to 0.5% |
| Final intercept | up to 0.0014 |
| Corrected counts | 551 values differ by 1, of 14,814,107 non-zero |
| Variable genes | same 3,000 genes, order changes |
| `scale.data` | up to 0.033 |

The audit recommended not reproducing it. The recommendation is now to **reproduce it**, isolated and commented, because otherwise a full Python run cannot match the reference on this dataset. It can be removed when a fixed sctransform becomes the reference.

### Q9. Orientation and layout

Scanpy and AnnData store cells in rows. A layout must be chosen for corrected counts, log values, residuals for a subset of genes, and model tables.

### Q10. Environment and licence

**Decided 2026-12-17: GPL-3**, with the official text in [LICENSE](../LICENSE), and a dedicated Python environment named `sctransform-python`.

MIT was considered first, so that everyone can use the package. That conflicts with porting from GPL-3 source: the GNU project states that a translation into another programming language counts as a modified version and [must stay under the same GPL](https://www.gnu.org/licenses/gpl-faq.html#TranslateCode).

| Option | Result |
|---|---|
| **A. GPL-3 (chosen)** | Anyone may use, modify and sell it, companies included. Distributed modified versions must stay GPL-3 with source |
| B. MIT with written permission | Needs agreement from the copyright holders of sctransform and glmGamPoi, including the code derived from DESeq2 |
| C. MIT by independent rewrite | Written only from the papers by people who have not read the GPL source. Incompatible with this project's method and documents |

Do not add an MIT `LICENSE` file unless B is obtained.

sctransform and glmGamPoi are GPL-3, and parts of glmGamPoi derive from DESeq2 code marked LGPL (≥ 3). A port written by following their source is likely to be a derivative work, so GPL-3 is the cautious choice. This is not legal advice.

### Q11. Optional paths

Several layers, reference models, `conserve.memory`, `batch_var`, `latent_var_nonreg` and `vars.to.regress` each add separate behaviour to validate.

## 2. Unverified

| Item | Why it matters |
|---|---|
| Size of the glmGamPoi versus fallback difference after regularisation, and on real data | Can now be measured; relevant to users who lack glmGamPoi |
| Agreement of the default Seurat path with sctransform on real data | Checked only on one synthetic matrix |
| Behaviour of compiled binaries | Only the release source was read |
| CRAN tarballs against Git tags | Matched by name, not content |
| Results from Seurat before 5.6.0 | The residual code changed there; older published results may differ |
| Numerical precision of `nlminb` in glmGamPoi | Needed to set the tolerance of step 8 |
| Supplementary files of the v2 paper, and full texts of references 3 and 4 | Not read |
| Class and version of the Seurat object files found on this machine | Not opened |
| Platform effects | Everything ran on one Apple Silicon Mac |

## 3. Repository housekeeping

`CLAUDE.md` and `.claude/` are ignored by Git, so collaborators and fresh clones will not have the project rules. Keep or change this as you prefer.
