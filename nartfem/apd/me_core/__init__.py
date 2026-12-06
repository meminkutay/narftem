"""nartfem.apd.me_core - the mechanistic-empirical building blocks of the distress prediction,
taken from the UPDAPSAC code (folder _UPDAPSAC_MinersLaw; Kutay and co-workers) with only the
imports changed to package-relative ones (and boto3 made optional).  Later edits, all optional
arguments that default to the original behaviour: f_sublayer_MEPDGmethod(custom=...),
processTrafficData(round_daily=...), and UPDAPSAC_STEP1 passing inps['layerSubTH'] /
inps['roundDailyAxles'] to them.

  UPDAPSAC_STEP1            preprocessor: traffic, sublayers, analysis points, climate, |E*|, thermal cracking
  f_rawTraf_to_AXL2         axle passes per month / load bin, AASHTO-93 ESALs
  f_sublayer_MEPDGmethod    sublayering;  MatLEA_Sub01_Find_LayNo: depth -> layer bookkeeping
  f_calc_freqMatrix         loading frequency and axle-group pass correction
  MCLIM_*, mclimutil*       climatic model (hourly file reader, finite-difference heat model, quintiles)
  f_construct_EstarMC, f_calculate_Estar_atQuintiles   |E*| master curve fit, aging, modulus per case
  f_calc_TCcrack, f_calc_ThermalStress, f_lin_interp1  thermal cracking
  f_njit_functions          transfer functions (Nf, plastic strain, wander, IRI), critical-strain search, superposition
  f_calc_distress_atrel     distress at reliability
  updapsutil                helpers (analysis locations, calibration constants, pass corrections, I/O)
"""
