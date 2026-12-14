# GPL-3 notice for the predictive-likelihood code

Two files of this package are derived from YADA (Yet Another DSGE Application, version of 6 October 2020) by
Anders Warne, Copyright 2006-2020 European Central Bank, which is released under the GNU General Public License,
version 3:

- `use_cases/7_consolidated_applications/fit_eval/predlik_wcc.m`
- `use_cases/7_consolidated_applications/fit_eval/predlik_condlik.m`

As derived work, these two files are distributed under the GNU General Public License, version 3 (or, at your
option, any later version). The full licence text is in `LICENSES/GPL-3.0.txt` (the standard GPL-3 text; copied
from the `COPYING` file of Dynare 6.3). The correspondence between these files and the YADA routines, and the
differences from YADA, are documented in `use_cases/7_consolidated_applications/fit_eval/NOTICE_YADA.md`.

Two further files are derived from Dynare 6.3 (Copyright Dynare Team, GPL-3):

- `use_cases/7_consolidated_applications/targeted_w/DsgeSmoother_ss.m` (lines of `matlab/kalman/DsgeSmoother.m`, up to the
  smoother call, returning the state space instead of smoothing)
- `use_cases/7_consolidated_applications/targeted_w/vec_smoother_h1.m` (the non-diffuse recursions of
  `matlab/kalman/missing_DiffuseKalmanSmootherH1_Z.m`, applied to many data sets at once)

These programs are distributed in the hope that they will be useful, but WITHOUT ANY WARRANTY; without even the
implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for
more details.

Any licence the authors choose for the rest of the package must be compatible with GPL-3 for these two files
(see README.md, section Licences).
