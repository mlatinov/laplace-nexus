# laplace-nexus

A kernel package for [Laplace](https://github.com/mlatinov/laplace) 0.3+: fourteen MCMC
transition kernels written in the `.lapkernel` sub-language, ready to use on their own
or to compose block by block in a `.lapsampler`.

They cover:

- **single-chain samplers:** random-walk, slice, Langevin, Hamiltonian;
- **population (ensemble) samplers;**
- **Hessian-based samplers;**
- **a global, diffusion-based proposal.**

Every kernel is exact: it leaves the posterior invariant, either by Metropolis–Hastings
or by construction (slice, orbit selection). Anything it learns, it learns only during
warmup.

---

## Contents

- [Install](#install)
- [Quick start](#quick-start)
- [Kernel catalogue](#kernel-catalogue)
- [Choosing a kernel](#choosing-a-kernel)
- [Kernel notes](#kernel-notes)
- [Testing](#testing)
- [Validation status](#validation-status)
- [References](#references)

---

## Install

```sh
laplace add laplace-nexus --git https://github.com/mlatinov/laplace-nexus --tag <version>
# or, from a local checkout
laplace add laplace-nexus --path ../laplace-nexus
```

Versions come from `laplace.toml` / `laplace.lock`, never from the `.lapsampler`.
`laplace sampler list` and `laplace doc nexus::<kernel>` show every kernel with its
documentation and tuning values.

> The examples below import the package as `nexus`. Use the name declared in this
> package's `laplace.toml`. A kernel is referenced by the name declared inside its file
> (`kernel <name> { ... }`), which `laplace sampler list` shows.

## Quick start

A single kernel on the whole model:

```sh
laplace sample model.laplace --data data.json --sampler nexus::walnuts --chains 4
```

Composed per block:

```text
sampler hybrid {
  library { import nexus }
  kernel {
    block(tau, eta) : adapt(nexus::walnuts)          // multiscale part
    rest            : nuts()
  }
}
```

A population kernel needs a `population` section:

```text
sampler ensemble {
  library { import nexus }
  kernel { rest : adapt(nexus::dream_zs) }
  population { size = 16; shared_archive { } }
}
```

Run population samplers with `--chains 8` or more (each chain is a population) and read
the **nested R-hat** and **population ESS**. R-hat across the members of one population
is not meaningful.

---

## Kernel catalogue

| File | Algorithm | Family | Uses | Ends in | Population |
|---|---|---|---|---|---|
| `adapt_metropolis.lapkernel` | Adaptive Metropolis | random walk | density | `propose` | – |
| `dr_metropolis.lapkernel` | Delayed-rejection Metropolis (2 stages) | random walk | density | `move` (own MH) | – |
| `multiple_try_metropolis.lapkernel` | Multiple-try Metropolis | random walk | density | `propose` | – |
| `slice.lapkernel` | Hit-and-run slice sampling, stepping out | slice | density | `move` | – |
| `zeus.lapkernel` | Ensemble slice sampling (differential move) | slice, ensemble | density | `move` | ✓ |
| `dream_zs.lapkernel` | DREAM(ZS): differential evolution, crossover, snooker | ensemble | density | `move` (own MH) | ✓ + archive |
| `mala.lapkernel` | Barker proposal (gradient-informed) | gradient | gradient | `propose` | – |
| `ep_mala.lapkernel` | Ensemble-preconditioned MALA | gradient, ensemble | gradient | `propose` | ✓ |
| `lanczos_stochastic_newton_mala.lapkernel` | Low-rank stochastic-Newton MALA (Lanczos) | Hessian-vector | gradient, Hv | `propose` | – |
| `ghmc.lapkernel` | Generalized HMC (partial momentum refresh) | Hamiltonian | gradient | `move` | – |
| `dr_hmc.lapkernel` | Delayed-rejection HMC (2 stages) | Hamiltonian | gradient | `move` (own MH) | – |
| `walnuts.lapkernel` | WALNUTS: within-orbit adaptive-step NUTS | Hamiltonian, NUTS | gradient | `move` | – |
| `MCLMC.lapkernel` | Microcanonical Langevin Monte Carlo | Hamiltonian-type | gradient | – | – |
| `ddmc.lapkernel` | Denoising-diffusion MCMC (empirical denoiser) | global proposal | density | `propose` | ✓ + archive |

A dash in *Ends in* means "see the kernel's doc block" (`laplace doc` shows it). *Own MH*
means the kernel computes its acceptance itself, then moves.

## Choosing a kernel

| Situation | Try |
|---|---|
| Cheap, well-behaved gradient | built-in `nuts()`. Nothing here beats it there |
| Funnels, hierarchical scales, NUTS divergences | `walnuts` |
| No usable gradient (ODE, simulator, solver), $d \lesssim 50$ | `dream_zs`, `zeus` |
| Same, with no tuning wanted | `zeus` |
| Strong linear correlation, usable gradient | `ep_mala` |
| Strong, position-dependent curvature, moderate $d$ | `lanczos_stochastic_newton_mala` |
| Several modes found during warmup | `ddmc` composed with a local kernel |
| Simple baselines and teaching | `adapt_metropolis`, `slice`, `mala` (Barker), `ghmc` |
| A random-walk or HMC chain that rejects too often | `dr_metropolis`, `dr_hmc`, `multiple_try_metropolis` |

---

## Kernel notes

### Single-chain classics

- **`adapt_metropolis`**: random-walk Metropolis whose diagonal proposal scale is
  learned during warmup and frozen after.
- **`dr_metropolis`**, **`dr_hmc`**: delayed rejection. When a first proposal is
  rejected, try a second, more cautious one, with the Tierney–Mira correction that keeps
  the pair exact.
- **`multiple_try_metropolis`**: draw several candidates, choose one by weight, and
  accept with the MTM ratio (Liu, Liang and Wong 2000).
- **`slice`**: hit-and-run slice sampling along a random direction (Neal 2003). No
  rejections.
- **`mala`**: the Barker proposal (Livingstone and Zanella 2022): a gradient-informed
  random walk that flips each coordinate's step toward higher density with a logistic
  probability, with a Metropolis–Hastings correction. It is more robust to step size than
  Langevin.
- **`ghmc`**: one leapfrog step plus a partial momentum refresh, so momentum persists
  across iterations (Horowitz 1991).
- **`MCLMC`**: microcanonical Langevin dynamics (Robnik et al. 2023). See the doc block
  for its adjustment.

### `dream_zs`: DREAM(ZS)

Gradient-free and affine invariant. Jumps along differences of archive states, on a
random subset of coordinates (crossover). The crossover probabilities are learned during
warmup; occasional snooker updates move along a line through an archive point.

| Tuning | Default | Role |
|---|---|---|
| `scale` | 1, adapted to 25% acceptance | multiplier on $\gamma = 2.38/\sqrt{2\delta d'}$ |
| `n_pairs` | 3 | largest number of difference pairs $\delta$ |
| `n_cr` | 3 | crossover values $m/n_{CR}$ |
| `p_snooker` | 0.1 | snooker frequency |
| `p_unit` | 0.2 | frequency of $\gamma = 1$ (mode hopping) |
| `b`, `b_star` | 0.05, 1e-6 | multiplicative and additive jitter |

Population of at least 16, with `shared_archive { }`. Expect to need long runs (12 000+
draws for the suite on 10-d targets); this is random-walk-type mixing.

### `zeus`: ensemble slice sampling

A one-dimensional slice update along the difference of two members of the other half
(Karamanis and Beutler 2021). No rejections. The direction scale $\mu$ is adapted so that
half of the bracket moves are expansions. About 5 densities per step. Population $> 2d$.

| Tuning | Default | Role |
|---|---|---|
| `mu` | 1, adapted (expansion fraction → 0.5) | direction scale |
| `max_out` | 50 | stepping-out budget (Neal's limit) |

### `ep_mala`: ensemble-preconditioned MALA

MALA whose preconditioner is the covariance of the other half of the population
(Leimkuhler, Matthews and Weare 2018): a dense metric from step one, with no metric
warmup. Needs population $\ge d + 1$. Costs $O(d^3)$ per member step.

| Tuning | Default | Role |
|---|---|---|
| `eps` | 0.5, adapted to 0.574 | step size |
| `ridge` | 1e-3 | ridge on the ensemble covariance (fraction of mean variance) |

### `lanczos_stochastic_newton_mala`: low-rank stochastic-Newton MALA

MALA with a local metric built from the $k$ dominant curvature directions, found by $k$
Lanczos steps on Hessian-vector products of the whitened Hessian (after Martin et al.
2012). Directions it doesn't resolve use the adapted diagonal metric. Costs $2k$
Hessian-vector products per step.

| Tuning | Default | Role |
|---|---|---|
| `eps` | 0.8, adapted to 0.574 | step size |
| `k` | 8 | Lanczos rank |
| `alpha` | **1** | SoftAbs sharpness. The curvature floor $1/\alpha$ in whitened units; 1 means "never wider than the diagonal metric" |
| `m` | adapted | diagonal inverse metric |

`alpha = 1` matters: with large `alpha`, flat directions get enormous steps and the chain
sticks on hierarchical models. The log-determinant is weighted by the squared Ritz-vector
norms, so that zero-padded Lanczos columns drop out for any `alpha`.

### `walnuts`: WALNUTS

NUTS whose leapfrog step adapts within each orbit (Bou-Rabee, Carpenter, Kleppe and Liu
2026). Every macro step of length $h$ uses $2^k$ micro steps, with $k$ the smallest
refinement keeping $|\Delta H| \le \delta$, or $k + 1$ (R2P, 2:1). A reversibility weight
corrects for the choice. A refinement search that fails, forward or reverse, is a
symmetric divergence.

| Tuning | Default | Role |
|---|---|---|
| `h` | 0.5, adapted (mean refinement → 1.5) | macro step |
| `delta` | 0.5 | energy-error budget per macro step |
| `max_depth` | 8 | at most $2^8$ macro steps per orbit |
| `max_refine` | 10 | at most $2^{10}$ micro steps per macro step |
| `jitter` | 0.2 | $h$ jittered in $h(1 \pm 0.2)$ |
| `m` | adapted | diagonal inverse metric |

The adaptation target (`refine`, 1.5) is this package's choice, not the paper's. Costs
3–6× NUTS's gradients on well-conditioned targets. Interpreted: slow on microsecond
densities.

### `ddmc`: denoising-diffusion MCMC

A global proposal (Hill 2026):
1. noise the current state up a ladder of noise levels;
2. denoise back down along a new path;
3. accept the whole path with an exact Metropolis–Hastings ratio.

The denoiser is the closed-form posterior mean under the population's shared archive, so
no training is needed. **Always compose it with a local kernel.** On its own its
proposals only reach archive points.

| Tuning | Default | Role |
|---|---|---|
| `sigma_min`, `sigma_max` | 0.05, 3 | ladder ends, in archive standard deviations |
| `n_levels` | 8 | ladder length $T$ |
| `tau_scale` | 1 | reverse-variance multiplier |

```text
sampler ddmc_local {
  library { import nexus }
  kernel { rest : seq(nexus::ddmc(n_levels = 6), repeat(3, adapt(mala()))) }
  population { size = 16; shared_archive { initial = 100; thin = 10; max = 300; } }
}
```

Each step costs $2T$ denoiser calls of $O(Md)$, with $M$ the archive size. Keep $M$ and
$T$ small when testing (`max = 100`, `n_levels = 4`).

---

## Testing

Each kernel has a directory under `tests/` with a `.lapsampler` and a config named after
the **sampler**, placed **beside it**:

```text
tests/Lanczos_mala/
├── test_lanczos_mala.lapsampler
└── test_lanczos_mala.test.toml     # same stem as the .lapsampler
```

```toml
kernel = "lanczos_mala"
[defaults]
chains = 8
warmup = 2000
draws  = 6000
thin   = 3
```

```sh
laplace sampler check ../../laplace/<kernel>.lapkernel             # parse and type-check
laplace sampler test  test_<kernel>.lapsampler                     # reference suite
laplace sampler test  test_<kernel>.lapsampler --sbc 200           # simulation-based calibration
```

- **Must-pass targets:** standard normal (10-d), correlated Gaussian (10-d),
  non-centred eight schools. **Report-only:** funnel, banana, bimodal mixture.
- **"Did not converge"** means "too few draws to decide", not "wrong". Raise the draws
  for that target in the config.
- **SBC on the hierarchical normal also tests mixing.** Local samplers with
  autocorrelated draws can fail it at the default budget even when exact. Retry with
  `--sbc-warmup 1000 --sbc-thin 40` before concluding there is a bug.
- `laplace release` runs every kernel through the must-pass tier before tagging.

## Validation status

As of December 2026, Laplace 0.3.0:

| Kernel | Suite (must-pass) | SBC (hierarchical normal) |
|---|---|---|
| `dream_zs` | estimates within $\lvert z \rvert < 2$; needs 12 000+ draws for the R-hat limits | pass (200) |
| `zeus` | pass | pass |
| `ep_mala` | pass | fails at default and long budgets; built-in MALA fails it too, under investigation |
| `lanczos_stochastic_newton_mala` | pass (8 × 6000) | pass (600, `--sbc-warmup 1000 --sbc-thin 40`) |
| `walnuts` | pass | pass (100) |
| `ddmc` (with local kernel) | correct moments on the 10-d normal; mode switching on a two-mode mixture | smoke only (10) |
| others | see `tests/` | see `tests/` |

## References

- Bou-Rabee, N., Carpenter, B., Kleppe, T. S., Liu, S. (2026). The Within-Orbit Adaptive
  Leapfrog No-U-Turn Sampler. *JMLR* 27(113).
- Hill, M. (2026). Exact global MCMC with denoising diffusion. arXiv:2609.00279.
- Horowitz, A. M. (1991). A generalized guided Monte Carlo algorithm. *Physics Letters B*.
- Karamanis, M., Beutler, F. (2021). Ensemble slice sampling. *Statistics and Computing* 31.
- Leimkuhler, B., Matthews, C., Weare, J. (2018). Ensemble preconditioning for Markov
  chain Monte Carlo simulation. *Statistics and Computing* 28.
- Liu, J. S., Liang, F., Wong, W. H. (2000). The multiple-try method and local
  optimization in Metropolis sampling. *JASA* 95.
- Martin, J., Wilcox, L., Burstedde, C., Ghattas, O. (2012). A stochastic Newton MCMC
  method for large-scale statistical inverse problems. *SIAM J. Sci. Comput.* 34.
- Livingstone, S., Zanella, G. (2022). The Barker proposal: combining robustness and
  efficiency in gradient-based MCMC. *JRSS B* 84.
- Neal, R. M. (2003). Slice sampling. *Annals of Statistics* 31.
- Robnik, J., De Luca, G. B., Silverstein, E., Seljak, U. (2023). Microcanonical
  Hamiltonian Monte Carlo. *JMLR* 24.
- ter Braak, C. J. F., Vrugt, J. A. (2008). Differential evolution Markov chain with
  snooker updater and fewer chains. *Statistics and Computing* 18.
- Tierney, L., Mira, A. (1999). Some adaptive Monte Carlo methods for Bayesian inference.
  *Statistics in Medicine* 18.
- Vrugt, J. A. et al. (2009). Accelerating MCMC simulation by differential evolution with
  self-adaptive randomized subspace sampling. *IJNSNS* 10.

## License

See [LICENSE](LICENSE).