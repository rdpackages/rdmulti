********************************************************************************
* RDMC: analysis of Regression Discontinuity Designs with multiple cutoffs
* !version 2.1.0 2026-12-29
* Authors: Matias Cattaneo, Rocío Titiunik, Gonzalo Vazquez-Bare
********************************************************************************

capture program drop rdmc
program define rdmc, eclass sortpreserve

	syntax varlist (min=2 max=2) [if] [in], Cvar(string) [pooled_opt(string) ///
														  DERIVvar(string) Pvar(string) Qvar(string) ///
														  Hvar(string) HRightvar(string) Bvar(string) BRightvar(string) ///
														  RHOvar(string) COVSvar(string) COVS_DROPvar(string) KERNELvar(string) ////
														  WEIGHTSvar(string) BWSELECTvar(string) VCEvar(string) level(real 95) ///
														  SCALEPARvar(string) SCALEREGULvar(string) fuzzy(string) ///
														  MASSPOINTSvar(string) BWCHECKvar(string) BWRESTRICTvar(string) STDVARSvar(string) ///
														  plot graph_opt(string) CONVentional verbose all detail vleverage NOCHECKS NOWARNINGS]

	
	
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
	
	capture confirm numeric variable `cvar'
	if _rc!=0 {
		di as error "cutoff variable has to be numeric"
		exit 108
	}
	
	qui sum `xvar' if `touse'
	local xmax = r(max)
	local xmin = r(min)
	qui sum `cvar' if `touse'
	local cmax = r(max)
	local cmin = r(min)
	
	if `cmax'>=`xmax' | `cmin'<=`xmin' {
		di as error "cutoff variable outside range of running variable"
		exit 125
	}
	
	tempvar rv_norm
	qui gen double `rv_norm' = `xvar' - `cvar'
	
	qui levelsof `cvar' if `touse', local(cutoff_list)
	local n_cutoffs: word count `cutoff_list'
	if !`n_cutoffs' error 2000
	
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
			di as error "lengths of bwselect and cvar have to coincide"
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
			di as error "lengths of vce and cvar have to coincide"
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

	tempname b V sampsis coefs CI_rb CI_cl pv_rb pv_cl SE_rb SE_cl H B b_bc b_cl Vdiag Vdiag_cl weights c_failed
	mat `b' = J(1,1,.)
	mat `V' = J(1,1,0)
	
	mat `sampsis' = J(2,`n_cutoffs'+2,.)
	mat `weights' = J(1,`n_cutoffs',.)
	mat `coefs' = J(1,`n_cutoffs'+2,.)
	mat `CI_rb' = J(2,`n_cutoffs'+2,.)
	mat `CI_cl' = J(2,`n_cutoffs'+2,.)
	mat `H' = J(2,`n_cutoffs'+2,.)
	mat `B' = J(2,`n_cutoffs'+2,.)
	mat `pv_rb' = J(1,`n_cutoffs'+2,.)
	mat `pv_cl' = J(1,`n_cutoffs'+2,.)
	mat `SE_rb' = J(1,`n_cutoffs'+2,.)
	mat `SE_cl' = J(1,`n_cutoffs'+2,.)
	

********************************************************************************
*** Calculate pooled estimate
********************************************************************************
	
	if "`verbose'"==""{
		local quietlylocal "quietly"
	}
	
	`quietlylocal' rdrobust `yvar' `rv_norm' if `touse', `pooled_opt' `fuzzy_opt' `pool_level_opt' `all_opt' `detail_opt' `vleverage_opt' `nochecks_opt' `nowarnings_opt'
	local pool_level = e(level)
	
	local se_rb_pooled = e(se_tau_rb)
	local tau_bc_pooled = e(tau_bc)
	local V_bc_pooled = e(se_tau_rb)^2
	
	local se_rb_pooled_cl = e(se_tau_cl)
	local tau_bc_pooled_cl = e(tau_cl)
	local V_bc_pooled_cl = e(se_tau_cl)^2
	
	mat `coefs'[1,`n_cutoffs'+2] = e(tau_cl)
	mat `CI_rb'[1,`n_cutoffs'+2] = e(ci_l_rb)
	mat `CI_rb'[2,`n_cutoffs'+2] = e(ci_r_rb)
	mat `CI_cl'[1,`n_cutoffs'+2] = e(ci_l_cl)
	mat `CI_cl'[2,`n_cutoffs'+2] = e(ci_r_cl)
	mat `H'[1,`n_cutoffs'+2] = e(h_l)
	mat `H'[2,`n_cutoffs'+2] = e(h_r)
	mat `B'[1,`n_cutoffs'+2] = e(b_l)
	mat `B'[2,`n_cutoffs'+2] = e(b_r)
	mat `sampsis'[1,`n_cutoffs'+2] = e(N_h_l)
	mat `sampsis'[2,`n_cutoffs'+2] = e(N_h_r)
	mat `pv_rb'[1,`n_cutoffs'+2] = e(pv_rb)
	mat `pv_cl'[1,`n_cutoffs'+2] = e(pv_cl)
	mat `SE_rb'[1,`n_cutoffs'+2] = e(se_tau_rb)
	mat `SE_cl'[1,`n_cutoffs'+2] = e(se_tau_cl)
	

	
********************************************************************************	
** Calculate cutoff-specific estimates and weights
********************************************************************************
	
	local count = 1
	local count_fail = 0
	foreach cutoff of local cutoff_list{

		* Compute cutoff-specific estimates

		if "`derivvar'"!=""{
			local deriv = `derivvar'[`count']
			local deriv_opt "deriv(`deriv')"
		}
		
		if "`pvar'"!=""{
			local p = `pvar'[`count']
			local p_opt "p(`p')"
		}
		
		if "`qvar'"!=""{
			local q = `qvar'[`count']
			local q_opt "q(`q')"
		}		
		
		if "`hvar'"!=""{
			local hleft = `hvar'[`count']
			local hright = `hrightvar'[`count']
			local h_opt "h(`hleft' `hright')"
		}
		
		if "`bvar'"!=""{
			local bleft = `bvar'[`count']
			local bright = `brightvar'[`count']
			local b_opt "b(`bleft' `bright')"
		}
		
		if "`rhovar'"!=""{
			local rho = `rhovar'[`count']
			local rho_opt "rho(`rho')"
		}

		if "`covsvar'"!=""{
			local covs = `covsvar'[`count']
			local covs_opt "covs(`covs')"
		}
		
		if "`covs_dropvar'"!=""{
			local covs_drop = `covs_dropvar'[`count']
			local covs_drop_opt "covs_drop(`covs_drop')"
		}
		
		if "`kernelvar'"!=""{
			local kernel = `kernelvar'[`count']
			local k_opt "kernel(`kernel')"
		}
		
		if "`weightsvar'"!=""{
			local weight_name = `weightsvar'[`count']
			local weights_opt "weights(`weight_name')"
		}
		
		if "`bwselectvar'"!=""{
			local bwselect = `bwselectvar'[`count']
			local bwselect_opt "bwselect(`bwselect')"
		}
		
		if "`vcevar'"!=""{
			local vce = `vcevar'[`count']
			local vce_opt "vce(`vce')"
		}
		
		if "`scaleparvar'"!=""{
			local scalepar = `scaleparvar'[`count']
			local scalepar_opt "scalepar(`scalepar')"
		}		
		
		if "`scaleregulvar'"!=""{
			local scaleregul = `scaleregulvar'[`count']
			local scaleregul_opt "scaleregul(`scaleregul')"
		}
		
		if "`masspointsvar'"!=""{
			local masspoints = `masspointsvar'[`count']
			local masspoints_opt "masspoints(`masspoints')"
		}
		
		if "`bwcheckvar'"!=""{
			local bwcheck = `bwcheckvar'[`count']
			local bwcheck_opt "bwcheck(`bwcheck')"
		}
		
		if "`bwrestrictvar'"!=""{
			local bwrestrict = `bwrestrictvar'[`count']
			local bwrestrict_opt "bwrestrict(`bwrestrict')"
		}
		
		if "`stdvarsvar'"!=""{
			local stdvars = `stdvarsvar'[`count']
			local stdvars_opt "stdvars(`stdvars')"
		}

		
		capture rdrobust `yvar' `rv_norm' if `cvar'==`cutoff' & `touse', `deriv_opt' `p_opt' `q_opt' `h_opt' `b_opt' `rho_opt' `covs_opt' `covs_drop_opt' ///
																		         `k_opt' `weights_opt' `bwselect_opt' `vce_opt' `scalepar_opt' `scaleregul_opt' ///
																		         `fuzzy_opt'  level(`level') `masspoints_opt' `bwcheck_opt' `bwrestrict_opt' `stdvars_opt' ///
																				 `all_opt' `detail_opt' `vleverage_opt' `nochecks_opt' `nowarnings_opt'
		
		local fit_rc = _rc
		local colname "`colname' c`count'"
		
		if `fit_rc'!=0 | missing(e(se_tau_rb)){
			if `count_fail'==0{
				mat `c_failed' = J(1,1,`cutoff')
			}
			else{
				mat `c_failed' = (`c_failed',`cutoff')
			}
			local ++count_fail
		}
		else {
			
			local colname_aux "`colname_aux' c`count'"
			* Only compare IDs from fits that use the same cluster variable.
			local id "`e(clustvar)'"
			if "`id'"!="" {
				local group : list posof "`id'" in cluster_vars
				if !`group' {
					local cluster_vars "`cluster_vars' `id'"
					local group : word count `cluster_vars'
					tempvar used_`group'
					qui gen byte `used_`group'' = 0
				}
				qui replace `used_`group'' = 1 if `touse' & `cvar'==`cutoff' & !missing(`id')
			}

			mat `b_bc' = (nullmat(`b_bc'),e(tau_bc))
			mat `Vdiag' = (nullmat(`Vdiag'),e(se_tau_rb)^2)
			mat `b_cl' = (nullmat(`b_cl'),e(tau_cl))
			mat `Vdiag_cl' = (nullmat(`Vdiag_cl'),e(se_tau_cl)^2)

			mat `coefs'[1,`count'] = e(tau_cl)
			mat `CI_rb'[1,`count'] = e(ci_l_rb)
			mat `CI_rb'[2,`count'] = e(ci_r_rb)
			mat `CI_cl'[1,`count'] = e(ci_l_cl)
			mat `CI_cl'[2,`count'] = e(ci_r_cl)
			mat `H'[1,`count'] = e(h_l)
			mat `H'[2,`count'] = e(h_r)
			mat `B'[1,`count'] = e(b_l)
			mat `B'[2,`count'] = e(b_r)
			mat `sampsis'[1,`count'] = e(N_h_l)
			mat `sampsis'[2,`count'] = e(N_h_r)
			mat `pv_rb'[1,`count'] = e(pv_rb)
			mat `pv_cl'[1,`count'] = e(pv_cl)
			mat `SE_rb'[1,`count'] = e(se_tau_rb)
			mat `SE_cl'[1,`count'] = e(se_tau_cl)
			
		}
		local ++count
	}

	* Compute weights
		
	if `count_fail' == `n_cutoffs' {
		di as error "rdrobust failed at every cutoff"
		exit 2000
	}
	local Nweight_l = 0
	local Nweight_r = 0
	forvalues i=1/`n_cutoffs' {
		if !missing(`sampsis'[1,`i']) {
			local Nweight_l = `Nweight_l' + `sampsis'[1,`i']
			local Nweight_r = `Nweight_r' + `sampsis'[2,`i']
		}
	}
	local tweight = 0
	local tweight_bc = 0
	local Vweight_bc = 0
	local Vweight_cl = 0
	local j = 0
	forvalues i=1/`n_cutoffs' {
		mat `weights'[1,`i'] = 0
		if missing(`sampsis'[1,`i']) continue
		local ++j
		local w = (`sampsis'[1,`i'] + `sampsis'[2,`i'])/(`Nweight_l' + `Nweight_r')
		mat `weights'[1,`i'] = `w'
		local tweight = `tweight' + `w'*`b_cl'[1,`j']
		local tweight_bc = `tweight_bc' + `w'*`b_bc'[1,`j']
		local Vweight_bc = `Vweight_bc' + `w'^2*`Vdiag'[1,`j']
		local Vweight_cl = `Vweight_cl' + `w'^2*`Vdiag_cl'[1,`j']
	}

	local tstat_weight = `tweight_bc'/sqrt(`Vweight_bc')
	local pval_weight = 2*normal(-abs(`tstat_weight'))
	local ci_l_weight = `tweight_bc' - invnormal(1-(1-`level'/100)/2)*sqrt(`Vweight_bc')
	local ci_r_weight = `tweight_bc' + invnormal(1-(1-`level'/100)/2)*sqrt(`Vweight_bc')

	local tstat_weight_cl = `tweight'/sqrt(`Vweight_cl')
	local pval_weight_cl = 2*normal(-abs(`tstat_weight_cl'))
	local ci_l_weight_cl = `tweight' - invnormal(1-(1-`level'/100)/2)*sqrt(`Vweight_cl')
	local ci_r_weight_cl = `tweight' + invnormal(1-(1-`level'/100)/2)*sqrt(`Vweight_cl')

	mat `b_bc' = (`b_bc',`tweight_bc')
	mat `Vdiag' = (`Vdiag',`Vweight_bc')
	mat `b_cl' = (`b_cl',`tweight')
	mat `Vdiag_cl' = (`Vdiag_cl',`Vweight_cl')

	mat `coefs'[1,`n_cutoffs'+1] = `tweight'
	mat `CI_rb'[1,`n_cutoffs'+1] = `ci_l_weight'
	mat `CI_rb'[2,`n_cutoffs'+1] = `ci_r_weight'
	mat `CI_cl'[1,`n_cutoffs'+1] = `ci_l_weight_cl'
	mat `CI_cl'[2,`n_cutoffs'+1] = `ci_r_weight_cl'
	mat `sampsis'[1,`n_cutoffs'+1] = `Nweight_l'
	mat `sampsis'[2,`n_cutoffs'+1] = `Nweight_r'
	mat `pv_rb'[1,`n_cutoffs'+1] = `pval_weight'
	mat `pv_cl'[1,`n_cutoffs'+1] = `pval_weight_cl'

	
	mat `SE_rb'[1,`n_cutoffs'+1] = sqrt(`Vweight_bc')
	mat `SE_cl'[1,`n_cutoffs'+1] = sqrt(`Vweight_cl')

	* Add pooled values to ereturn matrices
	
	mat `b_bc'= (`b_bc',`tau_bc_pooled')
	mat `Vdiag' = (`Vdiag',`V_bc_pooled')
	mat `b_cl'= (`b_cl',`tau_bc_pooled_cl')
	mat `Vdiag_cl' = (`Vdiag_cl',`V_bc_pooled_cl')
	

********************************************************************************
** Build b and V ereturn matrix
********************************************************************************
	
	if "`conventional'"==""{	
		mat `b' = `b_bc'
		mat `V' = diag(`Vdiag')
		local infer rb
	}
	else {
		mat `b' = `b_cl'
		mat `V' = diag(`Vdiag_cl')
		local infer cl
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
	
	local show_ci `CI_`infer''
	local show_pv `pv_`infer''
	local count = 1
	di as text "{hline 12}{c TT}{hline 67}"
	di as text "{ralign 12:Cutoff}" as text _col(10) "{c |}"	_col(18) "Coef." 					_col(27) "P>|z|"  				_col(34)  "[`level'% Conf. Int.]"	_col(55) "hl" 	_col(62) "hr"		_col(70) "Nh"				_col(75) "Weight"
	di as text "{hline 12}{c +}{hline 67}"

	if "`conventional'" == ""{
		foreach c of local cutoff_list{
			di as res %12.3f `c'  		as text _col(10) "{c |}"	as res	_col(13) %9.3f `coefs'[1,`count'] 		_col(20)  %8.2f `pv_rb'[1,`count']	_col(33) %8.2f `CI_rb'[1,`count'] %8.2f `CI_rb'[2,`count']				_col(51) %7.2f `H'[1,`count'] 			_col(58) %7.2f `H'[2,`count']			_col(66) %6.0f `sampsis'[1,`count']+`sampsis'[2,`count'] 				_col(72) %9.3f `weights'[1,`count']
			local ++count
		}	
	}
	else{
		foreach c of local cutoff_list{
			di as res %12.3f `c'  		as text _col(10) "{c |}"	as res	_col(13) %9.3f `coefs'[1,`count'] 		_col(20)  %8.2f `pv_cl'[1,`count']	_col(33) %8.2f `CI_cl'[1,`count'] %8.2f `CI_cl'[2,`count']				_col(51) %7.2f `H'[1,`count'] 			_col(58) %7.2f `H'[2,`count']			_col(66) %6.0f `sampsis'[1,`count']+`sampsis'[2,`count'] 				_col(72) %9.3f `weights'[1,`count']
			local ++count
		}
	}
	
	
	di as text "{hline 12}{c +}{hline 67}"
	di as res "{ralign 12:Weighted}"  		as text _col(10) "{c |}"	as res	_col(13) %9.3f `coefs'[1,`n_cutoffs'+1]	_col(20)  %8.2f `show_pv'[1,`n_cutoffs'+1]	_col(33) %8.2f `show_ci'[1,`n_cutoffs'+1] %8.2f `show_ci'[2,`n_cutoffs'+1] 	_col(51) %7.2f .					_col(58) %7.2f .					_col(66) %6.0f `sampsis'[1,`n_cutoffs'+1]+`sampsis'[2,`n_cutoffs'+1]	_col(80) "."
	di as res "{ralign 12:Pooled}"  		as text _col(10) "{c |}"	as res	_col(13) %9.3f `coefs'[1,`n_cutoffs'+2] 	_col(20)  %8.2f `show_pv'[1,`n_cutoffs'+2]	_col(33) %8.2f `show_ci'[1,`n_cutoffs'+2] %8.2f `show_ci'[2,`n_cutoffs'+2] 	_col(51) %7.2f `H'[1,`n_cutoffs'+2] 	_col(58) %7.2f `H'[2,`n_cutoffs'+2]	_col(66) %6.0f `sampsis'[1,`n_cutoffs'+2]+`sampsis'[2,`n_cutoffs'+2] 	_col(80) "."

	di as text "{hline 12}{c BT}{hline 67}"
	
	local group = 0
	foreach id of local cluster_vars {
		local ++group
		tempvar low high
		qui egen double `low' = min(`cvar') if `used_`group'', by(`id')
		qui egen double `high' = max(`cvar') if `used_`group'', by(`id')
		qui count if `low' < `high'
		if r(N) {
			di as text "Clusters span cutoffs. Weighted standard errors assume independent cutoff estimates."
			continue, break
		}
	}
	if `pool_level' != `level' di as text "Pooled CI uses `pool_level'%."
	if "`covsvar'" != ""{
		di as text "Covariate-adjusted estimates."
	}
	
	if `count_fail'>0{
		di as error "Warning: rdrobust could not run in one or more cutoffs."
		di as error "See {stata matlist e(c_failed)} for details."
	}
	
	
********************************************************************************	
** Plots
********************************************************************************	
	
	if "`plot'"!=""{
	
		tempvar aux_count aux_cutoffs aux_tag aux_ci_l aux_ci_r aux_pooled
		tempvar aux_ci_l_w aux_ci_r_w aux_w estimate lower upper weight
		qui egen `aux_tag' = tag(`cvar') if `touse'
		qui gen double `aux_cutoffs' = `cvar' if `aux_tag'==1
		sort `aux_cutoffs'
		qui gen `aux_count' = _n in 1/`n_cutoffs'
		qui gen double `aux_pooled' = `coefs'[1,`n_cutoffs'+2] in 1/`n_cutoffs'
		qui gen double `aux_w' = `coefs'[1,`n_cutoffs'+1] in 1/`n_cutoffs'
		qui gen double `aux_ci_l' = `show_ci'[1,`n_cutoffs'+2] in 1/`n_cutoffs'
		qui gen double `aux_ci_r' = `show_ci'[2,`n_cutoffs'+2] in 1/`n_cutoffs'
		qui gen double `aux_ci_l_w' = `show_ci'[1,`n_cutoffs'+1] in 1/`n_cutoffs'
		qui gen double `aux_ci_r_w' = `show_ci'[2,`n_cutoffs'+1] in 1/`n_cutoffs'
		qui gen double `estimate' = `coefs'[1,_n] in 1/`n_cutoffs'
		qui gen double `lower' = `show_ci'[1,_n] in 1/`n_cutoffs'
		qui gen double `upper' = `show_ci'[2,_n] in 1/`n_cutoffs'
		qui gen double `weight' = `weights'[1,_n] in 1/`n_cutoffs'

		twoway (rarea `aux_ci_r' `aux_ci_l' `aux_cutoffs', sort color(gs11%40)) ///
			   (rarea `aux_ci_r_w' `aux_ci_l_w' `aux_cutoffs', sort color(maroon%30)) ///
			   (rcap `lower' `upper' `aux_cutoffs', lcolor(navy)) ///
			   (scatter `estimate' `aux_cutoffs', mcolor(navy)) ///
			   (line `aux_pooled' `aux_cutoffs', lcolor(gs6)) ///
   			   (line `aux_w' `aux_cutoffs', lcolor(maroon)), ///
			   name(coefs, replace) ///
			   xtitle("Cutoff") ytitle("Treatment effect") ///
			   legend(order(4 "Cutoff-specific estimates" 3 "`level'% CI" 5 "Pooled with `pool_level'% CI" 6 "Weighted with `level'% CI" )) `graph_opt'
		
		* Plot weights
		
		twoway bar `weight' `aux_count', xtitle("Cutoff") ytitle("Weight") ///
											  ylabel(0(.2)1) ///
											  name(weights, replace) barwidth(.5)
		
	}
	

********************************************************************************	
** Return values
********************************************************************************

	matname `weights' `colname', columns(.) explicit

	local colname "`colname' weighted pooled"
	local colname_aux "`colname_aux' weighted pooled"

	matname `b' `colname_aux', columns(.) explicit
	matname `V' `colname_aux', explicit
	
	foreach result in sampsis coefs CI_rb CI_cl pv_rb pv_cl SE_rb SE_cl H B {
		matname ``result'' `colname', columns(.) explicit
	}
	foreach result in sampsis H B {
		matname ``result'' "left right", rows(.) explicit
	}
	ereturn post `b' `V'
	
	ereturn scalar tau_weight = `coefs'[1,`n_cutoffs'+1]
	ereturn scalar se_weight_rb = sqrt(`Vweight_bc')
	ereturn scalar pv_weight_rb = `pv_rb'[1,`n_cutoffs'+1]
	ereturn scalar ci_weight_l = `CI_rb'[1,`n_cutoffs'+1]
	ereturn scalar ci_weight_r = `CI_rb'[2,`n_cutoffs'+1]
	ereturn scalar N_h_l_weight = `sampsis'[1,`n_cutoffs'+1]
	ereturn scalar N_h_r_weight = `sampsis'[2,`n_cutoffs'+1]
	ereturn scalar tau_pool = `coefs'[1,`n_cutoffs'+2]
	ereturn scalar se_pool_rb = `se_rb_pooled'
	ereturn scalar pv_pool_rb = `pv_rb'[1,`n_cutoffs'+2]
	ereturn scalar ci_pool_l = `CI_rb'[1,`n_cutoffs'+2]
	ereturn scalar ci_pool_r = `CI_rb'[2,`n_cutoffs'+2]
	ereturn scalar h_l = `H'[1,`n_cutoffs'+2]
	ereturn scalar h_r = `H'[2,`n_cutoffs'+2]
	ereturn scalar N_h_l_pool = `sampsis'[1,`n_cutoffs'+2]
	ereturn scalar N_h_r_pool = `sampsis'[2,`n_cutoffs'+2]
	
	if `count_fail'>0{
		ereturn matrix c_failed = `c_failed'
	}

	ereturn matrix sampsis = `sampsis'
	ereturn matrix weights = `weights'
	ereturn matrix B = `B'
	ereturn matrix H = `H'
	ereturn matrix SE_cl = `SE_cl'
	ereturn matrix SE_rb = `SE_rb'
	ereturn matrix CI_cl = `CI_cl'
	ereturn matrix CI_rb = `CI_rb'
	ereturn matrix pv_cl = `pv_cl'
	ereturn matrix pv_rb = `pv_rb'
	ereturn matrix coefs = `coefs'
	
	ereturn local cmd "rdmc"
	
end
