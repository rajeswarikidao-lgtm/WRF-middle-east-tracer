# Operational Updates on `oper-isotope-v4.6.1`

**Base commit**: [`ee63caf2`](https://github.com/rajeswarikidao-lgtm/WRF-middle-east-tracer/commit/ee63caf2) (`isotope-decay-tracer-v4.6.1`, tag `rn-stageH-pass`)  
**Scope**: Host dust-routing alignment (`chem_opt=100`), exact double-precision release/decay timing for CFL-adaptive time stepping and warm restarts, differentiated land vs. dynamic sea-water `iodg` dry deposition (`rn_iodg_ddep_opt=3`), and all-layer MADE + radionuclide modal gravitational settling with unified surface `VDVG_2` (`aer_settle_opt` / `rn_settle_opt`).

---

## 1. Host Dust Emission Routing (`chem/emissions_driver.F`)

- Cherry-picked upstream fix `02335bbe` (`USE module_aerosols_soa_vbs_het, only: soa_vbs_addemiss`) so host `MADE-SORGAM` dust emissions (`dust_opt = 13`) under `chem_opt = 100` match operational dust concentrations that drive `rn_coag_opt = 1` and `rn_upt_opt = 2`.

---

## 2. Exact `REAL*8` Time Keeping for Adaptive `dt` & Warm Restarts

- **`chem/chem_driver.F` & `chem/module_input_tracer.F`**:
  - Changed `curr_secs` argument in `set_isotope_tracer` and `rn_release` from default single-precision `REAL` (`real(curr_secs)`) to double-precision `REAL*8` (`curr_secs`).
  - Passed `curr_secs + DBLE(grid%dt)` instead of `DBLE(ktau) * DBLE(grid%dt)` into `rn_decay` (`chem/chem_driver.F`) and `rn_decay_factor` inside `decay_and_release` (`chem/module_input_tracer.F`).
- **Why**: Under `use_adaptive_time_step = .true.` (e.g., `30..75 s`) and multi-segment daily restarts (`restart = .true.`, `override_restart_timers = .true.`), `ktau * dt` drifts when `dt` changes across steps, and single-precision `real(curr_secs)` loses sub-second precision past `~4.5 h` (`t_hours = REAL(curr_secs / 3600.0D0)`). Both release windows and radioactive decay are now exact across adaptive steps and segmented restarts.

---

## 3. Land vs. Dynamic Sea-Water `iodg` Dry Deposition (`rn_iodg_ddep_opt = 3`)

- **`Registry/registry.chem`**:
  - Extended `rn_iodg_ddep_opt` documentation/modes with `3 = land/sea rc`.
  - Added two `&chem` namelist controls (`max_domains`, `rh`):
    - `rn_iodg_rc_sea` (default `-1.`, units `s m-1`): when `> 0.`, prescribes a uniform sea-water surface resistance $r_{c,\text{sea}}$; when `<= 0.`, computes $r_{c,\text{sea}}$ dynamically via the two-film air–sea exchange formulation below.
    - `rn_iodg_sea_alpha` (default `5.0`, dimensionless): chemical enhancement factor $\alpha$ for $\text{I}_2$ reaction with dissolved iodide/organics in surface seawater.
- **`chem/module_dep_simple.F` (`wesely_driver`)**:
  - When `rn_opt == 1`, `p_iodg >= param_first_scalar`, and `rn_iodg_ddep_opt == 3`:
    - Identifies water/lake grid cells robustly across both USGS and MODIS land-use classifications:
      `(iland == iswater_temp) .OR. (ivgtyp(i,j) == config_flags%iswater) .OR. (config_flags%islake > 0 .AND. ivgtyp(i,j) == config_flags%islake)` (handling MODIS `ISWATER = 17`, `ISLAKE = 21` as well as `iswater_temp = 16`).
    - Over land: sets `srfres(p_iodg) = config_flags%rn_iodg_rc` (operational default `330 s m-1`).
    - Over sea/water with `rn_iodg_rc_sea > 0.`: sets `srfres(p_iodg) = config_flags%rn_iodg_rc_sea`.
    - Over sea/water with `rn_iodg_rc_sea <= 0.`: computes two-film Wanninkhof (2014) / Sander (2023) liquid-phase exchange resistance:
      - $U_{10} = \operatorname{clamp}\left(\frac{u_*}{0.40}\ln\frac{10}{\max(z_0, 10^{-6})},\, 0.5,\, 40.0\right)\text{ m s}^{-1}$
      - $H_{\text{dim}}(T_K) = 2.84 \exp\left(4300 \left(\frac{1}{T_K} - \frac{1}{298.15}\right)\right) \cdot 0.082057 \, T_K$
      - $Sc_w(T_C) = \max\left(200.0,\, 1.37\left(2116.8 - 136.25 T_C + 4.7353 T_C^2 - 0.092307 T_C^3 + 0.0007555 T_C^4\right)\right)$
      - $k_w = \frac{(1 + 0.251 U_{10}^2)\sqrt{660 / Sc_w}}{360000}\text{ m s}^{-1}$
      - $r_{c,\text{sea}} = \operatorname{clamp}\left(\frac{1}{\alpha \, H_{\text{dim}} \, k_w},\, 10.0,\, 10^5\right)\text{ s m}^{-1}$.
- **`chem/dry_dep_driver.F`**:
  - Added `CASE (2, 3)` in the `ddvel(:,:,p_iodg)` guard so Wesely velocities computed by `wesely_driver` are preserved for `opt = 3`.
  - Added `config_flags%rn_iodg_ddep_opt == 3` to the `rn_ddep_iodg` diagnostic accumulation guard.

---

## 4. All-Layer Modal Gravitational Settling & Unified Surface `VDVG_2` (`aer_settle_opt` / `rn_settle_opt`)

- **`Registry/registry.chem`**:
  - Added `&chem` namelist controls `aer_settle_opt` (`0` = off [default, bit-identical baseline], `1` = coarse mode only, `2` = all 3 MADE modes) and `aer_settle_vmax` (default `0.50 m s-1`), complementing `rn_settle_opt`, plus 3D diagnostic velocity fields `vsed_i0`, `vsed_i3`, `vsed_j0`, `vsed_j3`, `vsed_c0`, `vsed_c3`.
- **`chem/dry_dep_driver.F` & `chem/module_aerosols_soa_vbs_het.F` (`soa_vbs_het_settling_driver`)**:
  - Activated whenever `MAX(aer_settle_opt, rn_settle_opt) > 0` (`chem_opt = 100` / `RACM_SOA_VBS_HET_KPP`):
    - `eff_opt = 1`: settles host coarse mode (`soila`, `seas`, `antha`, `corn`) together with passive coarse radionuclide tracers (`iodac`, `csac`).
    - `eff_opt = 2`: settles all 3 MADE modes (Aitken `i`, Accumulation `j`, Coarse `c` host mass & number species) together with accumulation + coarse radionuclide tracers (`iodaj`, `csaj`, `iodac`, `csac`).
    - Modal geometric diameter `d_g` and particle density diagnostics are computed strictly from host MADE aerosol mass/number species, and velocities are capped at `aer_settle_vmax`.
- **Quadrature, Surface `VDVG_2` Unification & Column Solver**:
  - **Moment-shifted 7-point Gauss–Hermite quadrature** (`calc_mode_vsed_gh`): evaluates 0th-moment number settling around `d_g` and shifts 3rd-moment mass settling analytically to `d_g3 = d_g * exp(3 * ln^2(sigma_g))` with Cunningham slip and 8-iteration geometric Schiller–Naumann drag (`< 0.05%` relative error vs 100–400 pt references across all 3 MADE modes, eliminating the ~51% coarse-mode underestimation of unshifted GH7).
  - **Unified surface `VDVG_2`** (`calc_mode_vsed_gh` + moment-shifted `calc_mode_vturb_gh`): when `MAX(aer_settle_opt, rn_settle_opt) > 0`, surface dry deposition reuses `calc_mode_vsed_gh` so aloft and surface velocities share the exact same physics (`VDEP = VSED + VTURB`); when `0`, legacy `VDVG_2` runs unmodified.
  - **Implicit column transport** (`settle_column_implicit`): single-pass top-down `REAL(KIND=8)` backward-Euler flux solver in dry-air mass coordinates (unconditionally stable for `CFL > 1`, positive-definite, mass error `< 1e-15`), with bottom boundary flux `v_out(kts) = 0` so surface removal stays solely in `vertmx` + `ddvel`.
- **In-Repo Reference Derivation & Verification Script**:
  - `doc/chem_modal_settling/WRF_Chem_Modal_Settling_Analysis.pdf`
  - `doc/chem_modal_settling/make_settling_analysis_pdf.py`

---

## 5. Reference Operational `&dynamics` / `&chem` Namelist

```fortran
&dynamics
 tracer_opt                          = 11,
 tracer_adv_opt                      = 2,
/

&chem
 chem_opt                            = 100,
 ne_area                             = 123,
 conv_tr_wetscav                     = 0,
 iso_conv_wetscav                    = 0,
 aer_settle_opt                      = 0,     ! 0=off, 1=coarse (+iodac/csac), 2=all modes (+iodaj/csaj)
 aer_settle_vmax                     = 0.50,  ! settling velocity cap [m s-1]
 rn_opt                              = 1,
 rn_init_aj                          = 0.,
 rn_iod_frac_part                    = 0.2,
 rn_coag_opt                         = 1,
 rn_coag_factor                      = 1.,
 rn_upt_opt                          = 2,
 rn_upt_gamma                        = 0.001,
 rn_settle_opt                       = 0,     ! 0=off, 1=coarse (+iodac/csac)
 rn_aer_ddep_opt                     = 1,
 rn_iodg_ddep_opt                    = 3,
 rn_iodg_vd                          = 0.,
 rn_iodg_rc                          = 330.,
 rn_iodg_rc_sea                      = -1.,
 rn_iodg_sea_alpha                   = 5.,
 rn_iodg_dvj                         = 0.096,
 rn_wdep_opt                         = 1,
 rn_wdep_scale                       = 1.,
 rn_wdep_host_opt                    = 0,
 rn_wd_test_rain                     = 0.,
/
```

---

## 6. Verification Summary (`2026-11-22` `00..02 UTC`, `10 km` Gulf `d01`, `1h + 1h` Warm Restart)

- **Donor CAMS IC Transfer**: `116` host chemistry/aerosol species copied, radionuclide fields initialized cleanly at `0.0`.
- **Restart & CFL Stability**: Segment 1 (`00..01Z`) and Segment 2 (`01..02Z`, `restart = .true.`, `override_restart_timers = .true.`, adaptive `dt = 30..75 s`) completed with `SUCCESS COMPLETE WRF` and `0` CFL warnings.
- **Physical Budgets at `02:00 UTC`**:
  - All 5 state tracers active (`iodg`, `iodaj`, `iodac`, `csaj`, `csac` finite and $> 0$).
  - Adsorption (`rn_upt_opt = 2`) active: `RN_UPT_IODJ` + `RN_UPT_IODC` sum `1.461e+05 Bq/m²`.
  - Land/sea `iodg` dry deposition (`rn_iodg_ddep_opt = 3`) active: land sum `1.696e+05`, Gulf sea sum `1.124e+06`.
  - 2-hour domain activity budget closure ratios: **`I-131 = 1.0013`**, **`Cs-137 = 1.0011`**.
