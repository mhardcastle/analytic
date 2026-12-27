# analytic

This code runs the analytic models described by Hardcastle (2018:
https://ui.adsabs.harvard.edu/abs/2018MNRAS.475.2768H/abstract). Code
used to generate the plots from the paper is provided and can be used
for some additional examples.

## Installation

The analytic models require Python 3, NumPy, SciPy, Matplotlib, Astropy and pysynch, which uses the GNU Scientific Library (GSL). The code is packaged for installation with uv.

## Prerequisites

Install GSL and a C compiler before installing the Python dependencies.

    Linux (Debian/Ubuntu): sudo apt install libgsl-dev build-essential

    macOS (Homebrew): brew install gsl

## Install with uv

Clone the repository and install the dependencies:

```
git clone https://github.com/mhardcastle/analytic.git
cd analytic
uv sync
```

To run Python within the environment:

```
uv run python
```

or alternatively

```
source .venv/bin/activate
```
and work in the venv.

## Development

To install the development dependencies, including pytest and Ruff:

```
uv sync --group dev
```

## Basic use

All code needs to contain the line

```from solver import Evolve_RG```

`Evolve_RG` is the object that evolves a radio galaxy in a particular
environment. Methods of `Evolve_RG` are used to carry out the
operations the user wants.

You may find it useful to do

```
from synch_constants import *
```

which defines some constants and units.

Initialize the environment:

```
env = Evolve_RG('universal',M500=2e13)
```

Define a set of times over which you wish to solve for the dynamics,
then solve for them:

```
tmax = 200
tv = np.logspace(-5,np.log10(tmax),100)*Myr
Q = 1e38
env.solve(Q,tv)
```

The more time intervals you have, the more accurate (but also slower)
the solution.

After `env.solve`, results are stored as attributes of `env` in numpy
arrays matching the time array `tv`:

* `env.tv` are the time values supplied (s)
* `env.R` is lobe length (m)
* `env.Rp` is lobe width (m)
* `env.m1` is forward Mach number
* `env.mp1` is transverse Mach number 
* `env.vl` is lobe volume (m^3)
* `env.vt` is total volume (m^3)

If the integrator fails, `solve` raises `RuntimeError` before using the
incomplete result. Even when integration succeeds, check the physical
validity of the solution. For example, steep density profiles can give
a lobe volume (`env.vl`) larger than the total volume (`env.vt`).

You may want to calculate synchrotron emission:

```
env.findsynch(150e6)
env.findcorrection((150e6,1.4e9))
```

After this some more attributes are set:

* `env.nu_ref` is the reference frequency supplied (Hz)
* `env.B` is the magnetic field strength (T)
* `env.synch` is the uncorrected synchrotron luminosity at the
  reference frequency (W/Hz)
* `env.freqs` are the frequencies at which corrections were requested (Hz)
* `env.corrs` is an array of corrections with size (number of times, number of freqs).
* `env.corr_synch` is an array of synchrotron luminosities after
  correction with the same size as `env.corrs` (W/Hz)

At any time you may save the output

```
env.save('output.pickle')
```

Later on you can load it again:

```
new_env = Evolve_RG.load('output.pickle')
```

## Tests

The code in `test/test_plots.py` tests most of the key routines. It
takes a few minutes to run. To run just the solver regression tests, use
`uv run python -m pytest test/test_solver.py`.

## Paper

Code in the `paper` directory is from the 2018 paper. This has not been converted to Python 3 in order to preserve it as an archive of the actual code used at the time.
