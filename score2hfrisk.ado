*! Version : 0.00 12Apr2024
*! Authors : Dr Stephen Kaptoge
*!				 Dr Lisa Pennells
*!				 Dr Spencer Keene
*!				 Dr Wen Shi
*! Address : Cardiovascular Epidemiology Unit
*!           Dept of Public Health and Primary Care
*!           University of Cambridge
*!           Strangeways Research Laboratory
*!           Worts Causeway
*!           Cambridge CB1 8RN
*!           UK

/*----------------------------------------------------------------------------------------------------------
S Kaptoge: Apr 2024
* Stata program for calculation of SCORE2-HF HF risk score, with country/region specific recalibration.

ERFC/UKB-derived SCORE2-HF risk prediction model for estimation of 10-year HF risk,
with additional diabetes variables and adjustment for non-CVD death as competing risk using IPW weighted 
stratified Cox regression, and reclaibration to four ESC risk regions 

* required variables: 
bmi = body mass index in kg/m^2
sbp = systolic blood pressure in mmHg
ages = baseline age in years
sex = sex (1 = male, 2 = female)
smallbin = smoking as a binary variable (current = 1, other = 0)
hxdiabbin = history of diabetes as a binary variable (definite = 1, other = 0)
agediab = age at diagnosis of diabetes in years
hba1c_ifcc = glycated haemoglobin (HbA1c) in mmol/mol
egfr_ckdepi = estimated glomerular filtration rate (eGFR) using CKDEpi formula in ml/min/1.73m^2
hypdbin = antihypertensive medication use (current = 1, other = 0)

riskreg =  the risk region (1 = low, 2 = Moderate, 3 = high, 4 = very high) 
that applies to the country of residence of the individuals in the dataset 
(see separate table for risk region classification of each country)

relevant descriptive notes.
Jan 2024:	Inital script coded as stata dofile for risk score calculation in validation data
Apr 2024:	Above converted to current wrapper program for general use
Sep 2025:	Added [if] option to be applied at the end of calculations
------------------------------------------------------------------------------------------------------------*/

capture program drop score2hfrisk
program define score2hfrisk, rclass
	
	version 13
	syntax [if] [, riskreg(numlist integer max=1 >=1 <=104) replace percent shortlab rounded(integer 0) ///
	dppscale(real 0) noWEB WEBVERSion(integer 2) DETAILs RISKAGE nobinary attimes(numlist integer >= 0 max = 3) ///
	maxage(integer 90)]

	marksample touse, novarlist
	
	* preserve data in case calculation fails
	preserve
	* web settings
	local webopt = cond("`web'" == "noweb", 0, `webversion')
	local quinoi = "qui"
	`quinoi' {		/* start of quinoi */
		* calibration parameters
		local cnames = "riskreg   sex   b_cons10   b_slope10   b_cons30   b_slope30"
		local matrow1 = "1     1     0.2247      0.8758     1.2857      0.6971" 
		local matrow2 = "1     2    -0.0229      0.8181     1.6742      0.7311" 
		local matrow3 = "2     1     0.5441      0.8695     1.5053      0.6786" 
		local matrow4 = "2     2     0.3562      0.8511     2.1173      0.7724" 
		local matrow5 = "3     1     0.7070      0.7344     0.7495      0.3944" 
		local matrow6 = "3     2     0.7611      0.7779     1.6327      0.5536" 
		local matrow7 = "4     1     1.0927      0.6785     0.9650      0.3275" 
		local matrow8 = "4     2     1.2640      0.7459     1.7426      0.4598" 
		capture matrix drop calparms1
		foreach i of numlist 1(1)8 {
			local matrow = subinstr("`matrow`i''", "     ", ", ", .)
			local matrow = subinstr("`matrow`i''", "    ", ", ", .)
			di "`matrow'"
			matrix calparms1 = nullmat(calparms1) \ `matrow'
		}
		matrix colnames calparms1 = `cnames'
		matrix list calparms1
		clear
		svmat calparms1, names(col)
		list, sepby(riskreg) noobs abbrev(12)
		list riskreg sex b_*, sepby(riskreg) noobs abbrev(12)
		list riskreg sex b_*, sep(0) noobs abbrev(12) clean nolabel
		ds *, has(type numeric)
		local numvars = r(varlist)
		mkmat `numvars', matrix(calparms)
		tempfile calparms
		save `calparms'
		restore, preserve

		* drop variables from previous calculations if they exist
		capture ds _SCORE2HF_START - _SCORE2HF_END
		if _rc == 0 {
			drop `r(varlist)'
		}
		
		* check if required predictor variables exist
		local expvars = "sex ages sbp hypdbin bmi smallbin hxdiabbin agediab hba1c_ifcc lnegfr_ckdepi"
		noi confirm numeric variable `expvars'
		capture confirm variable riskreg, exact
		if _rc~=0 {
			if missing("`riskreg'") {
				noi di _newline as text "Please enter SCORE2-HF risk region (1 = Low, 2 = Moderate, 3 = High, 4 = Very high)"
				qui di _request(_answer)
				local riskreg = `answer'
			}
			local chkriskreg = inlist(`riskreg', 1, 2, 3, 4) | inlist(`riskreg', 101, 102, 103, 104)
			if `chkriskreg' == 0 {
				numlist "1(1)4 101(1)104"
				di as error "Invalid riskreg(`riskreg') specification, enter value among: `r(numlist)'"
				exit 197
			}
			gen riskreg = `riskreg'
			label define riskreg 1 "Europe Low" 2 "Europe Mod" 3 "Europe High" 4 "Europe vHigh", modify
			label define riskreg 101 "Asia Low" 102 "Asia Mod" 103 "Asia High" 104 "Asia vHigh", modify	
			label define riskreg 1 "Europe Low risk region" 2 "Europe Moderate risk region" 3 "Europe High risk region" 4 "Europe Very high risk region", modify
			label define riskreg 101 "Asia Low risk region" 102 "Asia Moderate risk region" 103 "Asia High risk region" 104 "Asia Very high risk region", modify
			label values riskreg riskreg
			label variable riskreg "SCORE2 risk region"
			local orderreg = "order riskreg, after(_SCORE2HF_START)"
		}
		else {
			capture confirm numeric variable riskreg, exact
			if _rc == 0 {
				 if "`replace'" == "replace" & !missing("`riskreg'") { 
					replace riskreg = `riskreg'
				}
			}
			else {
				di as error "variable riskreg is not numeric"
				des riskreg
				exit 197
			}
		}
				
		* generate marker for start of SCORE2-DM added variables
		gen _SCORE2HF_START = .
		`orderreg'		/* order risk region variable if generated above */

		* drop existing variables
		local dropvars1 = "cal?_* prerisk exprisk loglogpre logitpre"
		local dropvars2 = "b_cons* se_cons* b_slope* se_slope*"
		local dropvars = "`dropvars1' `dropvars2'"
		foreach var in `dropvars' {
			capture drop `var'
		}
		
		* required variables (with appropriate scaling)
		* drop existing derived variables
		local dropvars1 = "cages csbp cbmi cagediab chba1c_ifcc chba1cd_ifcc clnegfr_ckdepi2021 clnegfr"
		local dropvars2 = "lp_* s0*_m?_* p*_m?_*"
		local dropvars3 = ""
		local dropvars = "`dropvars1' `dropvars2' `dropvars3'"
		local varabbrev = c(varabbrev)
		nobreak {
			set varabbrev off
			foreach var in `dropvars' {
				capture drop `var'
			}
			set varabbrev `varabbrev'
		}
		* center variables and scale as appropriate
		local eqn_cages = "(ages - 60)/5"
		local eqn_csbp = "(sbp - 120)/20"
		local eqn_cbmi = "(bmi - 25)/5"
		local eqn_cagediab = "cond(hxdiabbin == 0, 0, (agediab - 50)/5)"
		local eqn_chba1c_ifcc = "(hba1c_ifcc - 31)/9.34"
		local eqn_chba1cd_ifcc = "cond(hxdiabbin == 0, 0, (hba1c_ifcc - 31)/9.34)"
		local eqn_clnegfr_ckdepi = "(lnegfr_ckdepi - 4.5)/0.15"
		capture clonevar hba1cd_ifcc = hba1c_ifcc
		if _rc == 0 {
			replace hba1cd_ifcc = cond(hxdiabbin == 0, 0, hba1c_ifcc)
		}
		capture clonevar lnegfr_ckdepi = lnegfr_ckdepi2021
		local expvars = "ages sbp bmi agediab hba1c_ifcc hba1cd_ifcc lnegfr_ckdepi"
		foreach expvar of varlist `expvars' {
			local expvarlab: variable label `expvar'
			local cvar = "c`expvar'"
			local cvareqn = "`eqn_`cvar''"
			gen `cvar' = `cvareqn'
			label variable `cvar' "Centered `expvarlab': `cvareqn'"
		}
		clonevar clnegfr = clnegfr_ckdepi
		local hxdiabbin = cond(inlist("`binary'", "nobinary"), "c.hxdiabbin", "1.hxdiabbin")
		local smallbin = cond(inlist("`binary'", "nobinary"), "c.smallbin", "1.smallbin")
		local hypdbin = cond(inlist("`binary'", "nobinary"), "c.hypdbin", "1.hypdbin")

		* linear predictors and baseline survival from ERFC cohorts median 
		* NB: code below copied from logfile generated by automated model fit/summary script in erfc_score2hf_mvmeta_rrcmprisk_v01.do

		* generate linear predictor and baseline survival from HF Cox FGR,	
		* sex = 1 (Men)
		generat lp_m1_ep_hfail =  + 0.4578*(cages) + 0.1456*(csbp) + 0.3065*(cbmi) + 0.4956*(`smallbin') + 0.1493*(`hxdiabbin') + 0.4629*(`hypdbin') + -0.0227*(c.cages#c.csbp) + -0.0154*(c.cages#c.cbmi) + -0.0624*(`smallbin'#c.cages) + 0.0342*(`hxdiabbin'#c.cages) + -0.0333*(`hypdbin'#c.cages) + -0.0443*(`hypdbin'#c.csbp) + 0.0027*(c.cbmi#c.cbmi) + -0.0258*(`hxdiabbin'#c.cagediab) + 0.1058*(chba1cd_ifcc) + -0.0298*(clnegfr) + 0.0046*(c.clnegfr#c.clnegfr) + -0.0175*(c.cages#c.chba1cd_ifcc) + 0.0031*(c.cages#c.clnegfr) if sex == 1
		generat s01_m1_ep_hfail = 0.9988 if sex == 1
		generat s05_m1_ep_hfail = 0.9928 if sex == 1
		generat s010_m1_ep_hfail = 0.9885 if sex == 1
		
		* sex = 2 (Women)
		replace lp_m1_ep_hfail =  + 0.5298*(cages) + 0.1460*(csbp) + 0.3100*(cbmi) + 0.7219*(`smallbin') + 0.2690*(`hxdiabbin') + 0.5420*(`hypdbin') + -0.0096*(c.cages#c.csbp) + -0.0257*(c.cages#c.cbmi) + -0.1064*(`smallbin'#c.cages) + 0.0149*(`hxdiabbin'#c.cages) + -0.0514*(`hypdbin'#c.cages) + -0.0511*(`hypdbin'#c.csbp) + -0.0058*(c.cbmi#c.cbmi) + -0.0921*(`hxdiabbin'#c.cagediab) + 0.1182*(chba1cd_ifcc) + -0.0528*(clnegfr) + 0.0045*(c.clnegfr#c.clnegfr) + -0.0113*(c.cages#c.chba1cd_ifcc) + 0.0034*(c.cages#c.clnegfr) if sex == 2
		replace s01_m1_ep_hfail = 0.9994 if sex == 2
		replace s05_m1_ep_hfail = 0.9961 if sex == 2
		replace s010_m1_ep_hfail = 0.9924 if sex == 2
		
		* t-year risk calculation from linear predictors and baseline survival
		local lpvars = "lp_*"
		local attimes1 = "10"
		foreach lpvar of varlist `lpvars' {
			foreach t of numlist `attimes1' {
				local s0var = subinstr("`lpvar'", "lp_", "s0`t'_", 1)
				local riskvar = subinstr("`lpvar'", "lp_", "p`t'_", 1)
				gen `riskvar' = 1 - `s0var'^exp(`lpvar')
				replace `riskvar' = `riskvar' - 1e-6 if `riskvar' == 1
			}
		}
		
		* merge calibration parameters
		capture confirm variable riskreg, exact
		if _rc ~= 0 {
			gen riskreg = `riskreg'
		}
		else {
			capture confirm numeric variable riskreg, exact
			if _rc == 0 {
				 if "`replace'" == "replace" & !missing("`riskreg'") { 
					replace riskreg = `riskreg'
				}
			}
			else {
				di as error "variable riskreg is not numeric"
				des riskreg
				exit 197
			}
		}
		merge m:1 riskreg sex using `calparms', nogenerate keep(master matched)
		local ytrans = "loglogexp"
		local xtrans = "loglogpre"
		local attimes = cond(missing("`attimes'"), "10 30", "`attimes'")
		foreach t of numlist `attimes' {
			local prerisk = "p10_m1_ep_hfail"
			local exprisk = "p`t'_m1_ep_hfail"
			local cal0risk = "cal0_`prerisk'"
			local cal1risk = "cal1_`exprisk'"
			capture `quinoi' clonevar `cal0risk' = `prerisk'
			capture `quinoi' gen prerisk = `cal0risk'
			capture `quinoi' gen exprisk = `exprisk'
			capture `quinoi' gen loglogpre = ln(-ln(1 - `cal0risk'))
			capture `quinoi' gen logitpre = logit(`cal0risk')
			local fx = "b_cons`t' + b_slope`t'*`xtrans'"
			local agevar = "ages"	/* age variable in dataset */
			local maxageval = cond(`t' <= 10, ., `maxage')			/* maximum age at risk, without extrapolations */
			local replcond = ""
			if `t' < `maxage' {
				local replcond = "if (`agevar' + `t') <= `maxageval'"
			}
			gen `cal1risk' = 1 - exp(-exp(`fx')) `replcond'
			capture `quinoi' label variable `cal0risk' "ERFC/UKB-HF 10-yr"
			capture `quinoi' label variable `cal1risk' "SCORE2-HF `t'-yr"
			capture `quinoi' label variable `exprisk' "Expected-HF `t'-yr"
			foreach j of numlist 0(1)1 {
				clonevar cal`j'_score2hf`t' = `cal`j'risk'
			}
			capture `quinoi' label variable cal0_score2hf`t' "ERFC/UKB `t'-yr"
			capture `quinoi' label variable cal1_score2hf`t' "SCORE2-HF `t'-yr"
			if !inlist(`t', 10) {
				drop cal0_score2hf`t'	/* cal0_* only relevant for 10-year risk */
			}
			foreach j of numlist 1(1)1 {
				clonevar score2hf`t' = `cal`j'risk'
			}
		}
		if "`percent'" == "percent" {
			local riskvars = "cal?_score2hf* score2hf*"
			foreach var of varlist `riskvars' {
				local varlab: variable label `var'
				replace `var' = 100*`var'		/* convert to percent risk */
				label variable `var' "`varlab' (%)"
			}
		}
		
		* calculate risk age if requested
		if !missing("`riskage'") {
			score2hfriskage if !missing(score2hf10)		/* call wrapper program below to calculate risk age */
		}
		
		* generate marker for end of SCORE2 added variables
		gen _SCORE2HF_END = .
	}		/* end of quinoi */
	
	* cancel restore if successful
	restore, not

	* keep minimal variables in dataset if nodetails
	if inlist(`webopt', 1, 2) {
		qui ds _SCORE2HF_START - _SCORE2HF_END
		local dropvars = r(varlist)
		local calvars = cond(inlist(`webopt', 1), "cal?_m?_risk score2hf??", "score2hf??")
		if !missing("`riskage'") {
			local calvars = "`calvars' ages riskage?"
		}
		if "`details'" ~= "details" {
			local keepvars = "_SCORE2HF_START riskreg `calvars' _SCORE2HF_END"
			qui ds `keepvars'
			local keepvars = r(varlist)
			local dropvars: list dropvars - keepvars
			drop `dropvars'
		}
	}
	
	* keep minimum riskage variables if nodetails
	if !missing("`riskage'") {
		if "`details'" ~= "details" {
			foreach k of numlist 2(1)3 5(1)6 {
				capture drop *riskage`k'
			}
		}
	}
	
	* describe and summarize risk variables
	qui recode _SCORE2HF_START - _SCORE2HF_END (* = .) if !(`touse')
	des _SCORE2HF_START - _SCORE2HF_END
	preserve
	qui keep if !missing(score2hf10)
	local calvars = cond(inlist(`webopt', 0, 1), "cal?_m?_risk score2hf??", "score2hf??")
	if !missing("`riskage'") {
		local calvars = "`calvars' ages riskage?"
	}
	bysort riskreg: tabstat `calvars', by(sex) stats(n mean sd min p25 p50 p75 max) ///
	col(stats) longstub varw(16)
	if !missing("`riskage'") {
		notes `calvars'
	}
	restore
	
end

* wrapper program to calculate risk age for SCORE2-DM
capture program drop score2hfriskage
program define score2hfriskage, rclass
	
	version 13
	syntax [if] [in] [, *]
	marksample touse, novarlist
	
	local dropvars = "riskage1 riskage2 riskage3 riskage4 riskage5 riskage6"
	foreach var in `dropvars' {
		capture drop `var'
	}
	local attimes = "10 30"
	foreach i of numlist 1(1)6 {
		gen riskage`i' = .
		local t = cond(`i' <= 3, "10", "30")
		label variable riskage`i' "SCORE2-HF`t' risk age`i'"
	}
	notes riskage1: "SCORE2-HF10 risk age1: Ideal RFx (smallbin = 0, hxdiabbin = 0, SBP = 125, hypdbin = 0, BMI = 25, eGFR = 90, HbA1c = 40)"
	notes riskage2: "SCORE2-HF10 risk age2: Ideal RFx (smallbin = 0, hxdiabbin = 0, SBP = 135, hypdbin = 0, BMI = 25, eGFR = 90, HbA1c = 40)"
	notes riskage3: "SCORE2-HF10 risk age3: Ideal RFx (smallbin = 0, hxdiabbin = 0, SBP = 140, hypdbin = 0, BMI = 25, eGFR = 90, HbA1c = 40)"
	notes riskage4: "SCORE2-HF30 risk age1: Ideal RFx (smallbin = 0, hxdiabbin = 0, SBP = 125, hypdbin = 0, BMI = 25, eGFR = 90, HbA1c = 40)"
	notes riskage5: "SCORE2-HF30 risk age2: Ideal RFx (smallbin = 0, hxdiabbin = 0, SBP = 135, hypdbin = 0, BMI = 25, eGFR = 90, HbA1c = 40)"
	notes riskage6: "SCORE2-HF30 risk age3: Ideal RFx (smallbin = 0, hxdiabbin = 0, SBP = 140, hypdbin = 0, BMI = 25, eGFR = 90, HbA1c = 40)"

	tempvar score2hf10pct score2hf30pct
	summ score2hf10
	gen `score2hf10pct' = cond(r(max) < 1, score2hf10*100, score2hf10)
	gen `score2hf30pct' = cond(r(max) < 1, score2hf30*100, score2hf30)
	* risk age estimation equations derived separately (see score2hfrisk_test.do)
	replace riskage1 = min(., 47.8811 + 12.6053*ln(`score2hf10pct') + 0.0786*`score2hf10pct'^1) if riskreg == 1 & sex == 1
	replace riskage1 = min(., 43.3490 + 12.6770*ln(`score2hf10pct') + 0.0853*`score2hf10pct'^1) if riskreg == 2 & sex == 1
	replace riskage1 = min(., 28.8297 + 14.9346*ln(`score2hf10pct') + 0.1121*`score2hf10pct'^1) if riskreg == 3 & sex == 1
	replace riskage1 = min(., 16.0990 + 16.6321*ln(`score2hf10pct') + 0.0015*`score2hf10pct'^2) if riskreg == 4 & sex == 1
	replace riskage1 = min(., 52.7373 + 11.5735*ln(`score2hf10pct') + 0.0710*`score2hf10pct'^1) if riskreg == 1 & sex == 2
	replace riskage1 = min(., 50.5473 + 11.1132*ln(`score2hf10pct') + 0.0735*`score2hf10pct'^1) if riskreg == 2 & sex == 2
	replace riskage1 = min(., 40.3476 + 12.1067*ln(`score2hf10pct') + 0.0928*`score2hf10pct'^1) if riskreg == 3 & sex == 2
	replace riskage1 = min(., 31.4655 + 12.8812*ln(`score2hf10pct') + 0.0013*`score2hf10pct'^2) if riskreg == 4 & sex == 2
	replace riskage2 = min(., 46.7444 + 12.9292*ln(`score2hf10pct') + 0.0805*`score2hf10pct'^1) if riskreg == 1 & sex == 1
	replace riskage2 = min(., 42.0970 + 13.0021*ln(`score2hf10pct') + 0.0874*`score2hf10pct'^1) if riskreg == 2 & sex == 1
	replace riskage2 = min(., 27.2101 + 15.3142*ln(`score2hf10pct') + 0.1150*`score2hf10pct'^1) if riskreg == 3 & sex == 1
	replace riskage2 = min(., 14.1152 + 17.0740*ln(`score2hf10pct') + 0.0016*`score2hf10pct'^2) if riskreg == 4 & sex == 1
	replace riskage2 = min(., 51.9703 + 11.6786*ln(`score2hf10pct') + 0.0721*`score2hf10pct'^1) if riskreg == 1 & sex == 2
	replace riskage2 = min(., 49.7591 + 11.2132*ln(`score2hf10pct') + 0.0748*`score2hf10pct'^1) if riskreg == 2 & sex == 2
	replace riskage2 = min(., 39.8200 + 12.4419*ln(`score2hf10pct') + 0.0012*`score2hf10pct'^2) if riskreg == 3 & sex == 2
	replace riskage2 = min(., 30.4980 + 13.0016*ln(`score2hf10pct') + 0.0013*`score2hf10pct'^2) if riskreg == 4 & sex == 2
	replace riskage3 = min(., 46.1539 + 13.0975*ln(`score2hf10pct') + 0.0815*`score2hf10pct'^1) if riskreg == 1 & sex == 1
	replace riskage3 = min(., 41.4466 + 13.1710*ln(`score2hf10pct') + 0.0885*`score2hf10pct'^1) if riskreg == 2 & sex == 1
	replace riskage3 = min(., 26.3688 + 15.5114*ln(`score2hf10pct') + 0.1165*`score2hf10pct'^1) if riskreg == 3 & sex == 1
	replace riskage3 = min(., 13.0837 + 17.3038*ln(`score2hf10pct') + 0.0016*`score2hf10pct'^2) if riskreg == 4 & sex == 1
	replace riskage3 = min(., 51.5815 + 11.7318*ln(`score2hf10pct') + 0.0726*`score2hf10pct'^1) if riskreg == 1 & sex == 2
	replace riskage3 = min(., 49.3594 + 11.2638*ln(`score2hf10pct') + 0.0755*`score2hf10pct'^1) if riskreg == 2 & sex == 2
	replace riskage3 = min(., 39.3743 + 12.5013*ln(`score2hf10pct') + 0.0012*`score2hf10pct'^2) if riskreg == 3 & sex == 2
	replace riskage3 = min(., 30.0075 + 13.0626*ln(`score2hf10pct') + 0.0013*`score2hf10pct'^2) if riskreg == 4 & sex == 2
	replace riskage4 = min(., 15.4530 + 15.8534*ln(`score2hf30pct') + 0.0866*`score2hf30pct'^1) if riskreg == 1 & sex == 1
	replace riskage4 = min(., 9.3256 + 16.2751*ln(`score2hf30pct') + 0.0919*`score2hf30pct'^1) if riskreg == 2 & sex == 1
	replace riskage4 = min(., -40.9638 + 27.7560*ln(`score2hf30pct') + 0.1838*`score2hf30pct'^1) if riskreg == 3 & sex == 1
	replace riskage4 = min(., 3.9876 + -120.3139*`score2hf30pct'^-.5 + 10.8628*`score2hf30pct'^.5) if riskreg == 4 & sex == 1
	replace riskage4 = min(., 24.4437 + 12.9624*ln(`score2hf30pct') + 0.0698*`score2hf30pct'^1) if riskreg == 1 & sex == 2
	replace riskage4 = min(., 23.3570 + 12.2672*ln(`score2hf30pct') + 0.0672*`score2hf30pct'^1) if riskreg == 2 & sex == 2
	replace riskage4 = min(., -0.9403 + 17.0628*ln(`score2hf30pct') + 0.1037*`score2hf30pct'^1) if riskreg == 3 & sex == 2
	replace riskage4 = min(., -24.6629 + 20.2713*ln(`score2hf30pct') + 0.1491*`score2hf30pct'^1) if riskreg == 4 & sex == 2
	replace riskage5 = min(., 13.4800 + 16.2598*ln(`score2hf30pct') + 0.0894*`score2hf30pct'^1) if riskreg == 1 & sex == 1
	replace riskage5 = min(., 7.1959 + 16.6906*ln(`score2hf30pct') + 0.0950*`score2hf30pct'^1) if riskreg == 2 & sex == 1
	replace riskage5 = min(., -44.3420 + 28.4397*ln(`score2hf30pct') + 0.1908*`score2hf30pct'^1) if riskreg == 3 & sex == 1
	replace riskage5 = min(., 1.8270 + -123.7129*`score2hf30pct'^-.5 + 11.1335*`score2hf30pct'^.5) if riskreg == 4 & sex == 1
	replace riskage5 = min(., 23.4182 + 13.0808*ln(`score2hf30pct') + 0.0708*`score2hf30pct'^1) if riskreg == 1 & sex == 2
	replace riskage5 = min(., 22.3213 + 12.3789*ln(`score2hf30pct') + 0.0682*`score2hf30pct'^1) if riskreg == 2 & sex == 2
	replace riskage5 = min(., -2.1938 + 17.2129*ln(`score2hf30pct') + 0.1056*`score2hf30pct'^1) if riskreg == 3 & sex == 2
	replace riskage5 = min(., -26.0892 + 20.4252*ln(`score2hf30pct') + 0.1526*`score2hf30pct'^1) if riskreg == 4 & sex == 2
	replace riskage6 = min(., 12.4549 + 16.4708*ln(`score2hf30pct') + 0.0908*`score2hf30pct'^1) if riskreg == 1 & sex == 1
	replace riskage6 = min(., 6.0896 + 16.9062*ln(`score2hf30pct') + 0.0966*`score2hf30pct'^1) if riskreg == 2 & sex == 1
	replace riskage6 = min(., -46.0945 + 28.7935*ln(`score2hf30pct') + 0.1945*`score2hf30pct'^1) if riskreg == 3 & sex == 1
	replace riskage6 = min(., 0.6639 + -125.3824*`score2hf30pct'^-.5 + 11.2783*`score2hf30pct'^.5) if riskreg == 4 & sex == 1
	replace riskage6 = min(., 22.8984 + 13.1408*ln(`score2hf30pct') + 0.0712*`score2hf30pct'^1) if riskreg == 1 & sex == 2
	replace riskage6 = min(., 21.7964 + 12.4354*ln(`score2hf30pct') + 0.0687*`score2hf30pct'^1) if riskreg == 2 & sex == 2
	replace riskage6 = min(., -2.8289 + 17.2886*ln(`score2hf30pct') + 0.1065*`score2hf30pct'^1) if riskreg == 3 & sex == 2
	replace riskage6 = min(., -26.8100 + 20.5020*ln(`score2hf30pct') + 0.1544*`score2hf30pct'^1) if riskreg == 4 & sex == 2
	foreach i of numlist 1(1)6 {
		replace riskage`i' = 0 if riskage`i' < 0
	}
end

exit		/* force exit to ignore example call below */

* example calls
score2hfrisk
score2hfrisk, riskreg(1) replace
score2hfrisk, riskreg(2) replace
score2hfrisk, riskreg(3) replace
score2hfrisk, riskreg(4) replace

