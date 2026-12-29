********************************************************************************
* RDMS: analysis of Regression Discontinuity Designs with multiple scores
* !version 2.1.0 2026-12-29
* Authors: Matias Cattaneo, Rocío Titiunik, Gonzalo Vazquez-Bare
********************************************************************************

capture program drop rdms
program define rdms, eclass sortpreserve

	syntax varlist (min=2 max=4) [if] [in], Cvar(string) [range(string) xnorm(string) pooled_opt(string) ///
														  DERIVvar(string) Pvar(string) Qvar(string) ///
														  Hvar(string) HRightvar(string) Bvar(string) BRightvar(string) ///
														  RHOvar(string) COVSvar(string) COVS_DROPvar(string) KERNELvar(string) ///
														  WEIGHTSvar(string) BWSELECTvar(string) VCEvar(string) level(real 95) ///
														  SCALEPARvar(string) SCALEREGULvar(string) fuzzy(string) ///
														  MASSPOINTSvar(string) BWCHECKvar(string) BWRESTRICTvar(string) STDVARSvar(string) ///
														  plot graph_opt(string) CONVentional all detail vleverage NOCHECKS NOWARNINGS]

	
********************************************************************************
** Setup and error checking
********************************************************************************
	
	marksample touse, novarlist
	if `level'<=0 | `level'>=100 {
		di as error "level() must be between 0 and 100"
		exit 198
	}
	
	tokenize `varlist'
	local yvar `1' 
	local xvar `2' 
	local xvar2 `3'
	local zvar `4'
	
	if "`xvar2'"!="" & "`zvar'"==""{
		di as error "Need to specify zvar when xvar2 is specified"
		exit 102
	}
	
	tokenize `cvar'
	local cvar `1'
	local cvar2 `2'
	
	if "`cvar2'"=="" & "`xvar2'"!=""{
		di as error "Too few variables specified in cvar"
		exit 102
	}
		
	if "`xvar2'"=="" & "`cvar2'"!="" {
		di as error "A second cutoff coordinate requires a second score"
		exit 198
	}
	confirm numeric variable `cvar' `cvar2'
	qui count if !missing(`cvar')
	local n_cutoffs = r(N)
	if !`n_cutoffs' error 2000
	qui count if missing(`cvar') in 1/`n_cutoffs'
	if r(N) error 198
	if "`cvar2'"!="" {
		qui count if missing(`cvar') != missing(`cvar2')
		if r(N) {
			di as error "Specify cutoff coordinates in pairs"
			exit 198
		}
		qui count if `touse' & !missing(`zvar') & !inlist(`zvar',0,1)
		if r(N) {
			di as error "Treatment indicator must be binary"
			exit 198
		}
	}

	if "`range'"!="" {
		confirm numeric variable `range'
		tokenize `range'
		if "`3'"!="" error 198
		tempvar range_c range_t
		if "`2'"=="" {
			* A single variable supplies a symmetric radius.
			qui gen double `range_c' = -`1'
			qui gen double `range_t' = `1'
		}
		else if "`xvar2'"=="" {
			* Two bounds on the original running variable.
			qui gen double `range_c' = `1' - `cvar'
			qui gen double `range_t' = `2' - `cvar'
		}
		else {
			* Left and right distances from the cutoff pair.
			qui gen double `range_c' = -abs(`1')
			qui gen double `range_t' = `2'
		}
		qui count if missing(`range_c', `range_t') | `range_c'>0 | `range_t'<0 in 1/`n_cutoffs'
		if r(N) error 198
	}

	if "`derivvar'"!=""{
		capture confirm numeric variable `derivvar'
		if _rc!=0 {
			di as error "deriv variable has to be numeric"
			exit 108
		}
		qui count if `derivvar'!=.
		local n_derivvar = r(N)
		if `n_derivvar' != `n_cutoffs' {
			di as error "lengths of derivvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`pvar'"!=""{
		capture confirm numeric variable `pvar'
		if _rc!=0 {
			di as error "p variable has to be numeric"
			exit 108
		}
		qui count if `pvar'!=.
		local n_pvar = r(N)
		if `n_pvar' != `n_cutoffs' {
			di as error "lengths of pvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`qvar'"!=""{
		capture confirm numeric variable `qvar'
		if _rc!=0 {
			di as error "q variable has to be numeric"
			exit 108
		}
		qui count if `qvar'!=.
		local n_qvar = r(N)
		if `n_qvar' != `n_cutoffs' {
			di as error "lengths of qvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`hvar'"!=""{
		capture confirm numeric variable `hvar'
		if _rc!=0 {
			di as error "h variable has to be numeric"
			exit 108
		}		
		qui count if `hvar'!=.
		local n_hvar = r(N)
		if `n_hvar' != `n_cutoffs' {
			di as error "lengths of hvar and cvar have to coincide"
			exit 125
		}
		if "`hrightvar'"==""{
			local hrightvar `hvar'
		}
		else {
			capture confirm numeric variable `hrightvar'
			if _rc!=0 {
				di as error "hright variable has to be numeric"
				exit 108
			}		
			qui count if `hrightvar'!=.
			local n_hrightvar = r(N)
			if `n_hrightvar' != `n_cutoffs' {
				di as error "lengths of hrightvar and cvar have to coincide"
				exit 125
			}
		}
	}
	
	if "`bvar'"!=""{
		capture confirm numeric variable `bvar'
		if _rc!=0 {
			di as error "b variable has to be numeric"
			exit 108
		}
		qui count if `bvar'!=.
		local n_bvar = r(N)
		if `n_bvar' != `n_cutoffs' {
			di as error "lengths of bvar and cvar have to coincide"
			exit 125
		}
		if "`brightvar'"==""{
			local brightvar `bvar'
		}
		else {
			capture confirm numeric variable `brightvar'
			if _rc!=0 {
				di as error "bright variable has to be numeric"
				exit 108
			}		
			qui count if `brightvar'!=.
			local n_brightvar = r(N)
			if `n_brightvar' != `n_cutoffs' {
				di as error "lengths of brightvar and cvar have to coincide"
				exit 125
			}
		}		
	}
	
	if "`rhovar'"!=""{
		capture confirm numeric variable `rhovar'
		if _rc!=0 {
			di as error "rho variable has to be numeric"
			exit 108
		}		
		qui count if `rhovar'!=.
		local n_rhovar = r(N)
		if `n_rhovar' != `n_cutoffs' {
			di as error "lengths of rhovar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`covsvar'"!=""{
		capture confirm string variable `covsvar'
		if _rc!=0 {
			di as error "covs variable has to be string"
			exit 108
		}
		qui count if `covsvar'!=""
		local n_covsvar = r(N)
		if `n_covsvar' != `n_cutoffs' {
			di as error "lengths of covsvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`covs_dropvar'"!=""{
		capture confirm string variable `covs_dropvar'
		if _rc!=0 {
			di as error "covs_drop variable has to be string"
			exit 108
		}
		qui count if `covs_dropvar'!=""
		local n_covs_dropvar = r(N)
		if `n_covs_dropvar' != `n_cutoffs' {
			di as error "lengths of covs_dropvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`kernelvar'"!=""{
		capture confirm string variable `kernelvar'
		if _rc!=0 {
			di as error "kernel variable has to be string"
			exit 108
		}
		qui count if `kernelvar'!=""
		local n_kernelvar = r(N)
		if `n_kernelvar' != `n_cutoffs' {
			di as error "lengths of kernelvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`weightsvar'"!=""{
		capture confirm string variable `weightsvar'
		if _rc!=0 {
			di as error "weights variable has to be string"
			exit 108
		}
		qui count if `weightsvar'!=""
		local n_weightsvar = r(N)
		if `n_weightsvar' != `n_cutoffs' {
			di as error "lengths of weightsvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`bwselectvar'"!=""{
		capture confirm string variable `bwselectvar'
		if _rc!=0 {
			di as error "bwselect variable has to be string"
			exit 108
		}
		qui count if `bwselectvar'!=""
		local n_bwselectvar = r(N)
		if `n_bwselectvar' != `n_cutoffs' {
			di as error "lengths of bwselectvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`vcevar'"!=""{
		capture confirm string variable `vcevar'
		if _rc!=0 {
			di as error "vce variable has to be string"
			exit 108
		}
		qui count if `vcevar'!=""
		local n_vcevar = r(N)
		if `n_vcevar' != `n_cutoffs' {
			di as error "lengths of vcevar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`scaleparvar'"!=""{
		capture confirm numeric variable `scaleparvar'
		if _rc!=0 {
			di as error "scalepar variable has to be numeric"
			exit 108
		}
		qui count if `scaleparvar'!=.
		local n_scaleparvar = r(N)
		if `n_scaleparvar' != `n_cutoffs' {
			di as error "lengths of scaleparvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`scaleregulvar'"!=""{
		capture confirm numeric variable `scaleregulvar'
		if _rc!=0 {
			di as error "scaleregul variable has to be numeric"
			exit 108
		}
		qui count if `scaleregulvar'!=.
		local n_scaleregulvar = r(N)
		if `n_scaleregulvar' != `n_cutoffs' {
			di as error "lengths of scaleregulvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`masspointsvar'"!=""{
		capture confirm string variable `masspointsvar'
		if _rc!=0 {
			di as error "masspoints variable has to be string"
			exit 108
		}
		qui count if `masspointsvar'!=""
		local n_masspointsvar = r(N)
		if `n_masspointsvar' != `n_cutoffs' {
			di as error "lengths of masspointsvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`bwcheckvar'"!=""{
		capture confirm string variable `bwcheckvar'
		if _rc!=0 {
			di as error "bwcheck variable has to be string"
			exit 108
		}
		qui count if `bwcheckvar'!=""
		local n_bwcheckvar = r(N)
		if `n_bwcheckvar' != `n_cutoffs' {
			di as error "lengths of bwcheckvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`bwrestrictvar'"!=""{
		capture confirm string variable `bwrestrictvar'
		if _rc!=0 {
			di as error "bwrestrict variable has to be string"
			exit 108
		}
		qui count if `bwrestrictvar'!=""
		local n_bwrestrictvar = r(N)
		if `n_bwrestrictvar' != `n_cutoffs' {
			di as error "lengths of bwrestrictvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`stdvarsvar'"!=""{
		capture confirm string variable `stdvarsvar'
		if _rc!=0 {
			di as error "stdvars variable has to be string"
			exit 108
		}
		qui count if `stdvarsvar'!=""
		local n_stdvarsvar = r(N)
		if `n_stdvarsvar' != `n_cutoffs' {
			di as error "lengths of stdvarsvar and cvar have to coincide"
			exit 125
		}
	}
	
	if "`fuzzy'"!=""{
		local fuzzy_opt "fuzzy(`fuzzy')"
	}
	if "`all'"!="" local all_opt "all"
	if "`detail'"!="" local detail_opt "detail"
	if "`vleverage'"!="" local vleverage_opt "vleverage"
	if "`nochecks'"!="" local nochecks_opt "nochecks"
	if "`nowarnings'"!="" local nowarnings_opt "nowarnings"
	
	local pool_level_opt "level(`level')"
	if regexm(lower("`pooled_opt'"), "(^|[ ,])level *[(]") local pool_level_opt ""

	tempname b V sampsis coefs CI_rb CI_cl pv_rb pv_cl SE_rb SE_cl H B b_bc b_cl V_rb V_cl
	
	if "`xnorm'"==""{
		mat `b' = J(1,`n_cutoffs',.)
		mat `V' = J(`n_cutoffs',`n_cutoffs',0)
		mat `b_bc' = J(1,`n_cutoffs',.)
		mat `V_rb' = J(`n_cutoffs',`n_cutoffs',0)
		mat `b_cl' = J(1,`n_cutoffs',.)
		mat `V_cl' = J(`n_cutoffs',`n_cutoffs',0)
		mat `sampsis' = J(2,`n_cutoffs',.)
		mat `coefs' = J(1,`n_cutoffs',.)
		mat `CI_rb' = J(2,`n_cutoffs',.)
		mat `CI_cl' = J(2,`n_cutoffs',.)
		mat `H' = J(2,`n_cutoffs',.)
		mat `B' = J(2,`n_cutoffs',.)
		mat `pv_rb' = J(1,`n_cutoffs',.)
		mat `pv_cl' = J(1,`n_cutoffs',.)
		mat `SE_rb' = J(1,`n_cutoffs',.)
		mat `SE_cl' = J(1,`n_cutoffs',.)
	} 
	else {
		mat `b' = J(1,`n_cutoffs'+1,.)
		mat `V' = J(`n_cutoffs'+1,`n_cutoffs'+1,0)
		mat `b_bc' = J(1,`n_cutoffs'+1,.)
		mat `V_rb' = J(`n_cutoffs'+1,`n_cutoffs'+1,0)
		mat `b_cl' = J(1,`n_cutoffs'+1,.)
		mat `V_cl' = J(`n_cutoffs'+1,`n_cutoffs'+1,0)
		mat `sampsis' = J(2,`n_cutoffs'+1,.)
		mat `coefs' = J(1,`n_cutoffs'+1,.)
		mat `CI_rb' = J(2,`n_cutoffs'+1,.)
		mat `CI_cl'= J(2,`n_cutoffs'+1,.)
		mat `H' = J(2,`n_cutoffs'+1,.)
		mat `B' = J(2,`n_cutoffs'+1,.)
		mat `pv_rb' = J(1,`n_cutoffs'+1,.)
		mat `pv_cl' = J(1,`n_cutoffs'+1,.)
		mat `SE_rb' = J(1,`n_cutoffs'+1,.)
		mat `SE_cl' = J(1,`n_cutoffs'+1,.)
	}


********************************************************************************	
** Calculate cutoff-specific estimates
********************************************************************************

	if "`xvar2'"==""{
		
		forvalues c = 1/`n_cutoffs'{
		
			local cutoff_`c' = round(`cvar'[`c'],.001)
		
			tempvar xc_`c'
			qui gen double `xc_`c'' = `xvar' - `cvar'[`c']

			if "`range'"==""{
				tempvar range_c range_t
				qui gen double `range_c' = .
				qui gen double `range_t' = .
				qui sum `xc_`c''
				qui replace `range_c' = r(min) in `c'
				qui replace `range_t' = r(max) in `c'
			}
			
			if "`derivvar'"!=""{
				local deriv = `derivvar'[`c']
				local deriv_opt "deriv(`deriv')"
			}
			
			if "`pvar'"!=""{
				local p = `pvar'[`c']
				local p_opt "p(`p')"
			}
			
			if "`qvar'"!=""{
				local q = `qvar'[`c']
				local q_opt "q(`q')"
			}		
			
			if "`hvar'"!=""{
				local hleft = `hvar'[`c']
				local hright = `hrightvar'[`c']
				local h_opt "h(`hleft' `hright')"
			}
			
			if "`bvar'"!=""{
				local bleft = `bvar'[`c']
				local bright = `brightvar'[`c']
				local b_opt "b(`bleft' `bright')"
			}
			
			if "`rhovar'"!=""{
				local rho = `rhovar'[`c']
				local rho_opt "rho(`rho')"
			}

			if "`covsvar'"!=""{
				local covs = `covsvar'[`c']
				local covs_opt "covs(`covs')"
			}
			
			if "`covs_dropvar'"!=""{
				local covs_drop = `covs_dropvar'[`c']
				local covs_drop_opt "covs_drop(`covs_drop')"
			}
			
			if "`kernelvar'"!=""{
				local kernel = `kernelvar'[`c']
				local k_opt "kernel(`kernel')"
			}
			
			if "`weightsvar'"!=""{
				local weights = `weightsvar'[`c']
				local weights_opt "weights(`weights')"
			}
			
			if "`bwselectvar'"!=""{
				local bwselect = `bwselectvar'[`c']
				local bwselect_opt "bwselect(`bwselect')"
			}
			
			if "`vcevar'"!=""{
				local vce = `vcevar'[`c']
				local vce_opt "vce(`vce')"
			}
			
			if "`scaleparvar'"!=""{
				local scalepar = `scaleparvar'[`c']
				local scalepar_opt "scalepar(`scalepar')"
			}		
			
			if "`scaleregulvar'"!=""{
				local scaleregul = `scaleregulvar'[`c']
				local scaleregul_opt "scaleregul(`scaleregul')"
			}
			
			if "`masspointsvar'"!=""{
				local masspoints = `masspointsvar'[`c']
				local masspoints_opt "masspoints(`masspoints')"
			}
		
			if "`bwcheckvar'"!=""{
				local bwcheck = `bwcheckvar'[`c']
				local bwcheck_opt "bwcheck(`bwcheck')"
			}
		
			if "`bwrestrictvar'"!=""{
				local bwrestrict = `bwrestrictvar'[`c']
				local bwrestrict_opt "bwrestrict(`bwrestrict')"
			}
		
			if "`stdvarsvar'"!=""{
				local stdvars = `stdvarsvar'[`c']
				local stdvars_opt "stdvars(`stdvars')"
			}		
			
			qui rdrobust `yvar' `xc_`c'' if `range_c'[`c']<=`xc_`c'' & `xc_`c''<=`range_t'[`c'] & `touse', `deriv_opt' `p_opt' `q_opt' `h_opt' `b_opt' `rho_opt' `covs_opt' `covs_drop_opt' ///
																										   `k_opt' `weights_opt' `bwselect_opt' `vce_opt' `scalepar_opt' `scaleregul_opt' ///
																										   `fuzzy_opt'  level(`level') `masspoints_opt' `bwcheck_opt' `bwrestrict_opt' `stdvars_opt' ///
																										   `all_opt' `detail_opt' `vleverage_opt' `nochecks_opt' `nowarnings_opt'
			
			local h_`c' = e(h_l)
			local n_h_`c' = e(N_h_l) + e(N_h_r)
			local tau_`c' = e(tau_cl)
			local se_rb_`c' = e(se_tau_rb)
			local pv_rb_`c' = e(pv_rb)
			local ci_l_`c' = e(ci_l_rb)
			local ci_r_`c' = e(ci_r_rb)
			
			local colname "`colname' c`c'"
			
			mat `b_bc'[1,`c'] = e(tau_bc)
			mat `V_rb'[`c',`c'] = e(se_tau_rb)^2
			mat `b_cl'[1,`c'] = e(tau_cl)
			mat `V_cl'[`c',`c'] = e(se_tau_cl)^2
			mat `coefs'[1,`c'] = e(tau_cl)
			mat `CI_rb'[1,`c'] = e(ci_l_rb)
			mat `CI_rb'[2,`c'] = e(ci_r_rb)
			mat `CI_cl'[1,`c'] = e(ci_l_cl)
			mat `CI_cl'[2,`c'] = e(ci_r_cl)
			mat `sampsis'[1,`c'] = e(N_h_l)
			mat `sampsis'[2,`c'] = e(N_h_r)
			mat `H'[1,`c'] = e(h_l)
			mat `H'[2,`c'] = e(h_r)
			mat `pv_rb'[1,`c'] = e(pv_rb)
			mat `pv_cl'[1,`c'] = e(pv_cl)
			mat `B'[1,`c'] = e(b_l)
			mat `B'[2,`c'] = e(b_r)
			mat `SE_rb'[1,`c'] = e(se_tau_rb)
			mat `SE_cl'[1,`c'] = e(se_tau_cl)

		}
	}
	
	else {
		
		forvalues c = 1/`n_cutoffs'{
		
			local cutoff_`c'_1 = round(`cvar'[`c'],.001)
			local cutoff_`c'_2 = round(`cvar2'[`c'],.001)
			local cutoff_`c' = abbrev("(`cutoff_`c'_1',`cutoff_`c'_2')",15)
		
			* Calculate (Euclidean) distance to cutoff
			
			tempvar xc_`c'
			qui gen double `xc_`c'' = sqrt((`xvar'-`cvar'[`c'])^2+(`xvar2'-`cvar2'[`c'])^2)*(2*`zvar'-1)
			
			if "`range'"==""{
				tempvar range_c range_t
				qui gen double `range_c' = .
				qui gen double `range_t' = .
				qui sum `xc_`c''
				qui replace `range_c' = r(min) in `c'
				qui replace `range_t' = r(max) in `c'
			}
			
			if "`derivvar'"!=""{
				local deriv = `derivvar'[`c']
				local deriv_opt "deriv(`deriv')"
			}
			
			if "`pvar'"!=""{
				local p = `pvar'[`c']
				local p_opt "p(`p')"
			}
			
			if "`qvar'"!=""{
				local q = `qvar'[`c']
				local q_opt "q(`q')"
			}		
			
			if "`hvar'"!=""{
				local hleft = `hvar'[`c']
				local hright = `hrightvar'[`c']
				local h_opt "h(`hleft' `hright')"
			}
			
			if "`bvar'"!=""{
				local bleft = `bvar'[`c']
				local bright = `brightvar'[`c']
				local b_opt "b(`bleft' `bright')"
			}
			
			if "`rhovar'"!=""{
				local rho = `rhovar'[`c']
				local rho_opt "rho(`rho')"
			}

			if "`covsvar'"!=""{
				local covs = `covsvar'[`c']
				local covs_opt "covs(`covs')"
			}

			if "`covs_dropvar'"!=""{
				local covs_drop = `covs_dropvar'[`c']
				local covs_drop_opt "covs_drop(`covs_drop')"
			}
			
			if "`kernelvar'"!=""{
				local kernel = `kernelvar'[`c']
				local k_opt "kernel(`kernel')"
			}
			
			if "`weightsvar'"!=""{
				local weights = `weightsvar'[`c']
				local weights_opt "weights(`weights')"	
			}
			
			if "`bwselectvar'"!=""{
				local bwselect = `bwselectvar'[`c']
				local bwselect_opt "bwselect(`bwselect')"
			}
			
			if "`vcevar'"!=""{
				local vce = `vcevar'[`c']
				local vce_opt "vce(`vce')"
			}
			
			if "`scaleparvar'"!=""{
				local scalepar = `scaleparvar'[`c']
				local scalepar_opt "scalepar(`scalepar')"
			}		
			
			if "`scaleregulvar'"!=""{
				local scaleregul = `scaleregulvar'[`c']
				local scaleregul_opt "scaleregul(`scaleregul')"
			}
			
			if "`masspointsvar'"!=""{
				local masspoints = `masspointsvar'[`c']
				local masspoints_opt "masspoints(`masspoints')"
			}
		
			if "`bwcheckvar'"!=""{
				local bwcheck = `bwcheckvar'[`c']
				local bwcheck_opt "bwcheck(`bwcheck')"
			}
		
			if "`bwrestrictvar'"!=""{
				local bwrestrict = `bwrestrictvar'[`c']
				local bwrestrict_opt "bwrestrict(`bwrestrict')"
			}
		
			if "`stdvarsvar'"!=""{
				local stdvars = `stdvarsvar'[`c']
				local stdvars_opt "stdvars(`stdvars')"
			}		

			qui rdrobust `yvar' `xc_`c'' if `range_c'[`c']<=`xc_`c'' & `xc_`c''<=`range_t'[`c'] & `touse', `deriv_opt' `p_opt' `q_opt' `h_opt' `b_opt' `rho_opt' `covs_opt' `covs_drop_opt' ///
																										   `k_opt' `weights_opt' `bwselect_opt' `vce_opt' `scalepar_opt' `scaleregul_opt' ///
																										   `fuzzy_opt'  level(`level') `masspoints_opt' `bwcheck_opt' `bwrestrict_opt' `stdvars_opt' ///
																										   `all_opt' `detail_opt' `vleverage_opt' `nochecks_opt' `nowarnings_opt'
			
			local h_`c' = e(h_l)
			local n_h_`c' = e(N_h_l) + e(N_h_r)
			local tau_`c' = e(tau_cl)
			local se_rb_`c' = e(se_tau_rb)
			local pv_rb_`c' = e(pv_rb)
			local ci_l_`c' = e(ci_l_rb)
			local ci_r_`c' = e(ci_r_rb)
			
			local colname "`colname' c`c'"
			
			mat `b_bc'[1,`c'] = e(tau_bc)
			mat `V_rb'[`c',`c'] = e(se_tau_rb)^2
			mat `b_cl'[1,`c'] = e(tau_cl)
			mat `V_cl'[`c',`c'] = e(se_tau_cl)^2
			mat `coefs'[1,`c'] = e(tau_cl)
			mat `CI_rb'[1,`c'] = e(ci_l_rb)
			mat `CI_rb'[2,`c'] = e(ci_r_rb)
			mat `CI_cl'[1,`c'] = e(ci_l_cl)
			mat `CI_cl'[2,`c'] = e(ci_r_cl)
			mat `sampsis'[1,`c'] = e(N_h_l)
			mat `sampsis'[2,`c'] = e(N_h_r)
			mat `H'[1,`c'] = e(h_l)
			mat `H'[2,`c'] = e(h_r)
			mat `pv_rb'[1,`c'] = e(pv_rb)
			mat `pv_cl'[1,`c'] = e(pv_cl)
			mat `B'[1,`c'] = e(b_l)
			mat `B'[2,`c'] = e(b_r)
			mat `SE_rb'[1,`c'] = e(se_tau_rb)
			mat `SE_cl'[1,`c'] = e(se_tau_cl)
			
			}
		
	}
	
	
********************************************************************************	
** Calculate pooled estimate
********************************************************************************
	
	if "`xnorm'"!=""{
		
		qui rdrobust `yvar' `xnorm' if `touse', `pooled_opt' `fuzzy_opt' `pool_level_opt' `all_opt' `detail_opt' `vleverage_opt' `nochecks_opt' `nowarnings_opt'
		local pool_level = e(level)
		
		local tau_pooled = e(tau_cl)
		local h_l_pooled = e(h_l)
		local h_r_pooled = e(h_r)
		local N_l_pooled = e(N_l)
		local N_r_pooled = e(N_r)
		local N_eff_l_pooled = e(N_h_l)
		local N_eff_r_pooled = e(N_h_r)
		
		if "`conventional'"==""{
			local se_rb_pooled = e(se_tau_rb)
			local pv_rb_pooled = e(pv_rb)
			local ci_l_pooled = e(ci_l_rb)
			local ci_r_pooled = e(ci_r_rb)
		}
		else{
			local se_rb_pooled = e(se_tau_cl)
			local pv_rb_pooled = e(pv_cl)
			local ci_l_pooled = e(ci_l_cl)
			local ci_r_pooled = e(ci_r_cl)
		}
		
		local colname "`colname' pooled"
		
		mat `b_bc'[1,`n_cutoffs'+1] = e(tau_bc)
		mat `V_rb'[`n_cutoffs'+1,`n_cutoffs'+1] = e(se_tau_rb)^2
		mat `b_cl'[1,`n_cutoffs'+1] = e(tau_cl)
		mat `V_cl'[`n_cutoffs'+1,`n_cutoffs'+1] = e(se_tau_cl)^2
		mat `coefs'[1,`n_cutoffs'+1] = e(tau_cl)
		mat `CI_rb'[1,`n_cutoffs'+1] = e(ci_l_rb)
		mat `CI_rb'[2,`n_cutoffs'+1] = e(ci_r_rb)
		mat `CI_cl'[1,`n_cutoffs'+1] = e(ci_l_cl)
		mat `CI_cl'[2,`n_cutoffs'+1] = e(ci_r_cl)
		mat `sampsis'[1,`n_cutoffs'+1] = e(N_h_l)
		mat `sampsis'[2,`n_cutoffs'+1] = e(N_h_r)
		mat `H'[1,`n_cutoffs'+1] = e(h_l)
		mat `H'[2,`n_cutoffs'+1] = e(h_r)
		mat `B'[1,`n_cutoffs'+1] = e(b_l)
		mat `B'[2,`n_cutoffs'+1] = e(b_r)
		mat `pv_rb'[1,`n_cutoffs'+1] = e(pv_rb)
		mat `pv_cl'[1,`n_cutoffs'+1] = e(pv_cl)
		mat `SE_rb'[1,`n_cutoffs'+1] = e(se_tau_rb)
		mat `SE_cl'[1,`n_cutoffs'+1] = e(se_tau_cl)
	}
	
********************************************************************************
** Build b and V ereturn matrix
********************************************************************************
	
	if "`conventional'"==""{	
		mat `b' = `b_bc'
		mat `V' = `V_rb'
	}
	else{
		mat `b' = `b_cl'
		mat `V' = `V_cl'
	}
	
********************************************************************************
** Display results
********************************************************************************

	di _newline
	if "`conventional'"==""{
		di as text "Cutoff-specific RD estimation with robust bias-corrected inference"	
	}
	else{
		di as text "Cutoff-specific RD estimation with conventional inference"
	}
	di as text "{hline 15}{c TT}{hline 64}"
	di as text "{ralign 15:Cutoff}" as text _col(14) "{c |}"	_col(23) "Coef." 					_col(33) "P>|z|"  				_col(43)  "[`level'% Conf. Int.]"	_col(64) "hl"	_col(71) "hr"	_col(79) "Nh"
	di as text "{hline 15}{c +}{hline 64}"

	
	if "`conventional'"==""{
		if "`xvar2'"==""{
			forvalues c = 1/`n_cutoffs'{
				di as res %15.3f `cutoff_`c''	as text _col(14) "{c |}"	as res	_col(19) %9.3f `coefs'[1,`c'] 			_col(29)  %9.3f `pv_rb'[1,`c']			_col(40) %9.2f `CI_rb'[1,`c'] %9.2f `CI_rb'[2,`c']						_col(60) %7.2f `H'[1,`c'] %7.2f `H'[2,`c'] 						_col(75) %6.0f `sampsis'[1,`c']+`sampsis'[2,`c']
			}
		}
		else{
			forvalues c = 1/`n_cutoffs'{
				di as res "{ralign 15: `cutoff_`c''}"	as text _col(14) "{c |}"	as res	_col(19) %9.3f `coefs'[1,`c'] 			_col(29)  %9.3f `pv_rb'[1,`c']			_col(40) %9.2f `CI_rb'[1,`c'] %9.2f `CI_rb'[2,`c']						_col(60) %7.2f `H'[1,`c'] %7.2f `H'[2,`c'] 						_col(75) %6.0f `sampsis'[1,`c']+`sampsis'[2,`c']
			}
		}

		if "`xnorm'"!=""{
			di as text "{hline 15}{c +}{hline 64}"
			di as res "{ralign 15:Pooled}"  		as text _col(14) "{c |}"	as res	_col(19) %9.3f `coefs'[1,`n_cutoffs'+1] 	_col(29)  %9.3f `pv_rb'[1,`n_cutoffs'+1]	_col(40) %9.2f `CI_rb'[1,`n_cutoffs'+1] %9.2f `CI_rb'[2,`n_cutoffs'+1] 	_col(60) %7.2f `H'[1,`n_cutoffs'+1] %7.2f `H'[2,`n_cutoffs'+1] 	_col(75) %6.0f `sampsis'[1,`n_cutoffs'+1]+`sampsis'[2,`n_cutoffs'+1]
			di as text "{hline 15}{c BT}{hline 64}"
		}
		else {
			di as text "{hline 15}{c BT}{hline 64}"
		}	
	}
	else{
		if "`xvar2'"==""{
			forvalues c = 1/`n_cutoffs'{
				di as res %15.3f `cutoff_`c''	as text _col(14) "{c |}"	as res	_col(19) %9.3f `coefs'[1,`c'] 			_col(29)  %9.3f `pv_cl'[1,`c']			_col(40) %9.2f `CI_cl'[1,`c'] %9.2f `CI_cl'[2,`c']						_col(60) %7.2f `H'[1,`c'] %7.2f `H'[2,`c'] 						_col(75) %6.0f `sampsis'[1,`c']+`sampsis'[2,`c']
			}
		}
		else{
			forvalues c = 1/`n_cutoffs'{
				di as res "{ralign 15: `cutoff_`c''}"	as text _col(14) "{c |}"	as res	_col(19) %9.3f `coefs'[1,`c'] 			_col(29)  %9.3f `pv_cl'[1,`c']			_col(40) %9.2f `CI_cl'[1,`c'] %9.2f `CI_cl'[2,`c']						_col(60) %7.2f `H'[1,`c'] %7.2f `H'[2,`c'] 						_col(75) %6.0f `sampsis'[1,`c']+`sampsis'[2,`c']
			}
		}

		if "`xnorm'"!=""{
			di as text "{hline 15}{c +}{hline 64}"
			di as res "{ralign 15:Pooled}"  		as text _col(14) "{c |}"	as res	_col(19) %9.3f `coefs'[1,`n_cutoffs'+1] 	_col(29)  %9.3f `pv_cl'[1,`n_cutoffs'+1]	_col(40) %9.2f `CI_cl'[1,`n_cutoffs'+1] %9.2f `CI_cl'[2,`n_cutoffs'+1] 	_col(60) %7.2f `H'[1,`n_cutoffs'+1] %7.2f `H'[2,`n_cutoffs'+1] 	_col(75) %6.0f `sampsis'[1,`n_cutoffs'+1]+`sampsis'[2,`n_cutoffs'+1]
			di as text "{hline 15}{c BT}{hline 64}"
		}
		else {
			di as text "{hline 15}{c BT}{hline 64}"
		}
	}
	

********************************************************************************
** Plots
********************************************************************************
	
	if "`xnorm'"!="" {
		if `pool_level' != `level' di as text "Pooled CI uses `pool_level'%."
	}
	if "`plot'"!="" {
		tempvar aux_count estimate lower upper
		local show_ci `CI_rb'
		if "`conventional'"!="" local show_ci `CI_cl'
		qui gen `aux_count' = _n in 1/`n_cutoffs'
		qui gen double `estimate' = `coefs'[1,_n] in 1/`n_cutoffs'
		qui gen double `lower' = `show_ci'[1,_n] in 1/`n_cutoffs'
		qui gen double `upper' = `show_ci'[2,_n] in 1/`n_cutoffs'
		local xmax_range = `n_cutoffs'+.2
		local legend_order `"2 "Estimate" 1 "`level'% CI""'
		if "`xnorm'"!="" {
			tempvar aux_ci_l aux_ci_r aux_pooled
			qui gen double `aux_ci_l' = `ci_l_pooled' in 1/`n_cutoffs'
			qui gen double `aux_ci_r' = `ci_r_pooled' in 1/`n_cutoffs'
			qui gen double `aux_pooled' = `tau_pooled' in 1/`n_cutoffs'
			local band "(rarea `aux_ci_r' `aux_ci_l' `aux_count', sort color(gs11))"
			local line "(line `aux_pooled' `aux_count', lcolor(gs6))"
			local legend_order `"3 "Estimate" 2 "`level'% CI" 4 "Pooled estimate" 1 "`pool_level'% pooled CI""'
		}
		twoway `band' (rcap `lower' `upper' `aux_count', lcolor(navy)) ///
			(scatter `estimate' `aux_count', mcolor(navy)) `line', ///
			yline(0, lpattern(shortdash) lcolor(black)) ///
			xtitle("Cutoff") ytitle("Treatment effect") legend(order(`legend_order')) ///
			xlabel(1(1)`n_cutoffs') xscale(range(0.8 `xmax_range')) `graph_opt'
	}

********************************************************************************
** Return values
********************************************************************************

	matname `b' `colname', columns(.) explicit
	matname `V' `colname', explicit
	
	foreach result in sampsis coefs CI_rb CI_cl pv_rb pv_cl SE_rb SE_cl H B {
		matname ``result'' `colname', columns(.) explicit
	}
	foreach result in sampsis H B {
		matname ``result'' "left right", rows(.) explicit
	}
	ereturn post `b' `V'
	
	ereturn matrix sampsis = `sampsis'
	ereturn matrix B = `B'
	ereturn matrix H = `H'
	ereturn matrix SE_cl = `SE_cl'
	ereturn matrix SE_rb = `SE_rb'
	ereturn matrix CI_cl = `CI_cl'
	ereturn matrix CI_rb = `CI_rb'
	ereturn matrix pv_cl = `pv_cl'
	ereturn matrix pv_rb = `pv_rb'
	ereturn matrix coefs = `coefs'
	
	ereturn local cmd "rdms"

end
