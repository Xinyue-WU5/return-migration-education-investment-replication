/****************************************************************************************
Replication do-file
Project: Return Migration and Educational Investments in Children in China: Hukou Differences and the Role of Parental Coresidence
Author: Xinyue Wu, Mariana Amorim
Last updated: 2026-01-27

NOTES FOR REPLICATION:
User-written commands needed:
   - khb       (for KHB decomposition)
   - mimrgns   (MI-friendly margins)
****************************************************************************************/

version 18.0
clear all
set more off

*------------------------------------------------------------
* Load data
*------------------------------------------------------------
use "ceps_return_migration.dta", clear


//==============================================================================
// Multiple imputation (MI)
//==============================================================================

* Set MI style
mi set flong

* Register variables
mi register imputed paexp feducg fjobcg meducg mjobcg acperf ecosts
mi register regular ids sweight retmig ruralhk ruralloc male onlychd age stlb_3c outeduinv time outeduinv_d time_d logouteduinv logtime

* Chained equations MI (multinomial logit for categorical covariates)
mi impute chained ///
    (mlogit) paexp fjobcg feducg mjobcg meducg acperf ecosts ///
    = i.retmig i.ruralhk i.male i.onlychd i.ruralloc c.age, ///
    add(30) burnin(5) rseed(123) noisily augment

* Quick check
mi xeq: summarize


//==============================================================================
// IPW generation (within each imputation)
//==============================================================================

* Propensity score model
mi xeq: quietly logit retmig ///
    i.ruralhk c.age ///
    i.feducg i.fjobcg i.meducg i.mjobcg ///
    i.male i.acperf i.paexp i.onlychd i.ecosts i.ruralloc ///
    [pweight = sweight]

mi xeq: predict double pscore, pr

* Inverse probability weight
mi xeq: gen double ipw = cond(retmig == 1, 1/pscore, 1/(1 - pscore))

* Combined weight (survey weight × IPW)
mi xeq: gen double combo_wt = sweight * ipw

* Diagnostics
mi xeq: summarize ipw, detail
mi xeq: summarize combo_wt, detail


//==============================================================================
// Descriptive statistics after MI for covariates (Table 1)
//==============================================================================

mi svyset [pweight=sweight]

* Continuous
mi estimate: svy: mean age outeduinv time
mi estimate: svy: mean age outeduinv time, over(retmig)

* Binary (as proportions)
mi estimate, cmdok: svy: proportion ruralhk ruralloc male onlychd outeduinv_d time_d
mi estimate, cmdok: svy: proportion ruralhk ruralloc male onlychd outeduinv_d time_d, over(retmig)

* Mean differences by retmig via linear probability regression (binary outcomes)
local binvars ruralhk ruralloc male onlychd outeduinv_d time_d
foreach v of local binvars {
    di as txt "Testing difference by retmig for: `v'"
    mi estimate, cmdok: svy: regress `v' i.retmig
}

* Categorical (as proportions)
mi estimate, cmdok: svy: proportion acperf feducg meducg fjobcg mjobcg ecosts paexp stlb_3c
mi estimate, cmdok: svy: proportion acperf feducg meducg fjobcg mjobcg ecosts paexp stlb_3c, over(retmig)


//==============================================================================
// Table 2: KHB decomposition
//==============================================================================

* Binary outcomes
mi estimate, cmdok dots: ///
    khb logit outeduinv_d retmig || i.stlb_3c [pw = combo_wt], ///
    concomitant(c.age i.ruralhk i.ruralloc i.male i.onlychd i.acperf i.feducg i.meducg i.fjobcg i.mjobcg i.ecosts i.paexp) summary robust

mi estimate, cmdok dots: ///
    khb logit outeduinv_d retmig || i.stlb_3c [pw = combo_wt], ///
    concomitant(c.age i.ruralhk i.ruralloc i.male i.onlychd i.acperf i.feducg i.meducg i.fjobcg i.mjobcg i.ecosts i.paexp) summary ape robust

mi estimate, cmdok dots: ///
    khb logit time_d retmig || i.stlb_3c [pw = combo_wt], ///
    concomitant(c.age i.ruralhk i.ruralloc i.male i.onlychd i.acperf i.feducg i.meducg i.fjobcg i.mjobcg i.ecosts i.paexp) summary robust

mi estimate, cmdok dots: ///
    khb logit time_d retmig || i.stlb_3c [pw = combo_wt], ///
    concomitant(c.age i.ruralhk i.ruralloc i.male i.onlychd i.acperf i.feducg i.meducg i.fjobcg i.mjobcg i.ecosts i.paexp) summary ape robust

* Continuous 
mi estimate, cmdok dots: ///
    khb regress logouteduinv retmig || i.stlb_3c [pw = combo_wt], ///
    concomitant(c.age i.ruralhk i.ruralloc i.male i.onlychd i.acperf i.feducg i.meducg i.fjobcg i.mjobcg i.ecosts i.paexp) summary robust

mi estimate, cmdok dots: ///
    khb regress logtime retmig || i.stlb_3c [pw = combo_wt], ///
    concomitant(c.age i.ruralhk i.ruralloc i.male i.onlychd i.acperf i.feducg i.meducg i.fjobcg i.mjobcg i.ecosts i.paexp) summary ape robust

//==============================================================================
// Figure 1: AME on probability outcomes (outeduinv_d, time_d)
//==============================================================================
local outcomes_prob outeduinv_d time_d

tempfile ame_prob
postfile pf1 int outcome_num double ame se ll ul using "`ame_prob'", replace

local i = 0
foreach y of local outcomes_prob {
    local ++i

    quietly mi estimate: ///
        logit `y' i.retmig c.age i.ruralhk i.ruralloc i.male i.onlychd i.acperf i.feducg i.meducg i.fjobcg i.mjobcg i.ecosts i.paexp [pweight = combo_wt], vce(robust)

    quietly mimrgns, dydx(i.retmig) predict(pr)

    matrix T = r(table)
    local cidx = colnumb(T, "1.retmig")
    if missing(`cidx') {
        local cn : colnames T
        foreach nm of local cn {
            if strpos("`nm'", ".retmig") {
                local cidx = colnumb(T, "`nm'")
                continue, break
            }
        }
    }
    if missing(`cidx') {
        di as err "Could not locate AME column for retmig in r(table)."
        di as err "Run: matrix list r(table) after mimrgns to inspect column names."
        exit 498
    }

    scalar ame = T[rownumb(T,"b"),  `cidx']
    scalar se  = T[rownumb(T,"se"), `cidx']
    scalar ll  = T[rownumb(T,"ll"), `cidx']
    scalar ul  = T[rownumb(T,"ul"), `cidx']

    post pf1 (`i') (ame) (se) (ll) (ul)
}
postclose pf1

use "`ame_prob'", clear
gen str10 ame_label = string(ame, "%9.3f")

twoway ///
    (scatter outcome_num ame, mcolor(black) msymbol(D) msize(small) ///
        mlabel(ame_label) mlabcolor(black) mlabpos(6) mlabsize(small)) ///
    (rcap ll ul outcome_num, horizontal lcolor(black) lwidth(medthick)), ///
    xline(0, lcolor(stred) lpattern(dash)) ///
    xtitle("AME of return migration") ///
    ytitle("") legend(off) ///
    graphregion(color(white)) plotregion(margin(zero)) ///
    ylabel(1 "Probability of out-of-school spending" ///
           2 "Probability of time investment", angle(0) labsize(small) nogrid) ///
    yscale(range(0.5 2.5)) ///
    xscale(range(-0.10 0.02)) ///
    ymtick(##2)



//==============================================================================
// Figure 2: AME on conditional amounts (log outcomes -> percent change)
//==============================================================================
local outcomes_amt logouteduinv logtime

tempfile ame_amt
postfile pf2 int outcome_num double ame se ll ul using "`ame_amt'", replace

local i = 0
foreach y of local outcomes_amt {
    local ++i

    quietly mi estimate, dots: ///
        regress `y' i.retmig c.age i.ruralhk i.ruralloc i.male i.onlychd i.acperf i.feducg i.meducg i.fjobcg i.mjobcg i.ecosts i.paexp [pweight = combo_wt] ///
        if !missing(`y'), vce(robust)

    quietly mimrgns, dydx(1.retmig)

    matrix T = r(table)
    local cidx = colnumb(T, "1.retmig")
    if missing(`cidx') {
        local cn : colnames T
        foreach nm of local cn {
            if strpos("`nm'", ".retmig") {
                local cidx = colnumb(T, "`nm'")
                continue, break
            }
        }
    }
    if missing(`cidx') {
        di as err "Could not locate AME column for retmig in r(table)."
        exit 498
    }

    scalar ame = T[rownumb(T,"b"),  `cidx']
    scalar se  = T[rownumb(T,"se"), `cidx']
    scalar ll  = T[rownumb(T,"ll"), `cidx']
    scalar ul  = T[rownumb(T,"ul"), `cidx']

    post pf2 (`i') (ame) (se) (ll) (ul)
}
postclose pf2

use "`ame_amt'", clear

* Convert log-point effect to percent change
gen double pc  = 100*(exp(ame)-1)
gen double pcl = 100*(exp(ll)-1)
gen double pcu = 100*(exp(ul)-1)

gen str12 pc_label = string(pc, "%9.1f") + "%"

twoway ///
    (scatter outcome_num pc, mcolor(black) msymbol(D) msize(small) ///
        mlabel(pc_label) mlabcolor(black) mlabpos(6) mlabsize(small)) ///
    (rcap pcl pcu outcome_num, horizontal lcolor(black) lwidth(medthick)), ///
    xline(0, lcolor(stred) lpattern(dash)) ///
    xtitle("Percent change in investment amount (conditional on investing)", size(small)) ///
    ytitle("") legend(off) ///
    graphregion(color(white)) plotregion(margin(zero)) ///
    ylabel(1 "Conditional expense out-of-school" ///
           2 "Conditional amount of quality time", angle(0) labsize(small) nogrid) ///
    yscale(range(0.5 2.5)) ///
    xscale(range(-35 15)) ///
    ymtick(##2)



//==============================================================================
// Figure 3: AME on probability outcomes by hukou status (ruralhk)
//==============================================================================
local outcomes_prob outeduinv_d time_d

tempfile ame_prob_hk
postfile pf3 int outcome_num byte ruralhk double ame se ll ul using "`ame_prob_hk'", replace

local i = 0
foreach y of local outcomes_prob {
    local ++i
    foreach r in 0 1 {
        quietly mi estimate, dots: ///
            logit `y' i.retmig c.age i.ruralloc i.male i.onlychd i.acperf i.feducg i.meducg i.fjobcg i.mjobcg i.ecosts i.paexp if ruralhk == `r' ///
            [pweight = combo_wt], vce(robust)

        quietly mimrgns, dydx(i.retmig) predict(pr)

        matrix T = r(table)
        local cidx = colnumb(T, "1.retmig")
        if missing(`cidx') {
            local cn : colnames T
            foreach nm of local cn {
                if strpos("`nm'", ".retmig") {
                    local cidx = colnumb(T, "`nm'")
                    continue, break
                }
            }
        }
        if missing(`cidx') {
            di as err "Could not locate AME column for 1.retmig (ruralhk=`r')."
            exit 498
        }

        scalar ame = T[rownumb(T,"b"),  `cidx']
        scalar se  = T[rownumb(T,"se"), `cidx']
        scalar ll  = T[rownumb(T,"ll"), `cidx']
        scalar ul  = T[rownumb(T,"ul"), `cidx']

        post pf3 (`i') (`r') (ame) (se) (ll) (ul)
    }
}
postclose pf3

use "`ame_prob_hk'", clear

* Outcome label
cap label drop outcome_lbl
label define outcome_lbl 1 "Probability of out-of-school spending" 2 "Probability of time investment"
label values outcome_num outcome_lbl

* Hukou label
cap label drop rur_lbl
label define rur_lbl 0 "Urban" 1 "Rural"
label values ruralhk rur_lbl

gen str10 ame_label = string(ame, "%9.3f")

gen double outcome_pos = outcome_num
replace outcome_pos = outcome_num - 0.12 if ruralhk == 0
replace outcome_pos = outcome_num + 0.12 if ruralhk == 1

twoway ///
    (rcap ll ul outcome_pos if ruralhk==0, horizontal lcolor(stblue)) ///
    (scatter outcome_pos ame if ruralhk==0, mcolor(stblue) msymbol(D) msize(small) ///
        mlabel(ame_label) mlabcolor(stblue) mlabpos(6) mlabsize(small)) ///
    (rcap ll ul outcome_pos if ruralhk==1, horizontal lcolor(stred)) ///
    (scatter outcome_pos ame if ruralhk==1, mcolor(stred) msymbol(O) msize(small) ///
        mlabel(ame_label) mlabcolor(stred) mlabpos(6) mlabsize(small)), ///
    xline(0, lcolor(stred) lpattern(dash)) ///
    xtitle("AME of return migration") ///
    ytitle("") ///
    legend(order(2 "Urban" 4 "Rural") pos(4) ring(0) cols(1)) ///
    graphregion(color(white)) plotregion(margin(zero)) ///
    ylabel(1 "Probability of out-of-school spending" 2 "Probability of time investment", ///
           angle(0) labsize(small) nogrid) ///
    yscale(range(0.5 2.5)) ///
    ymtick(##2)



//==============================================================================
// Figure 4: AME on conditional amounts by hukou status (percent change)
//==============================================================================
local outcomes_amt logouteduinv logtime

tempfile ame_amt_hk
postfile pf4 int outcome_num byte ruralhk double ame se ll ul using "`ame_amt_hk'", replace

local i = 0
foreach y of local outcomes_amt {
    local ++i
    foreach r in 0 1 {

        quietly mi estimate, dots: ///
            regress `y' i.retmig c.age i.ruralloc i.male i.onlychd i.acperf i.feducg i.meducg i.fjobcg i.mjobcg i.ecosts i.paexp if ruralhk == `r' ///
            [pweight = combo_wt], vce(robust)

        quietly mimrgns, dydx(1.retmig)

        matrix T = r(table)
        local cidx = colnumb(T, "1.retmig")
        if missing(`cidx') {
            local cn : colnames T
            foreach nm of local cn {
                if strpos("`nm'", ".retmig") {
                    local cidx = colnumb(T, "`nm'")
                    continue, break
                }
            }
        }
        if missing(`cidx') {
            di as err "Could not locate AME column for 1.retmig (ruralhk=`r')."
            exit 498
        }

        scalar ame = T[rownumb(T,"b"),  `cidx']
        scalar se  = T[rownumb(T,"se"), `cidx']
        scalar ll  = T[rownumb(T,"ll"), `cidx']
        scalar ul  = T[rownumb(T,"ul"), `cidx']

        post pf4 (`i') (`r') (ame) (se) (ll) (ul)
    }
}
postclose pf4

use "`ame_amt_hk'", clear

cap label drop outcome_lbl
label define outcome_lbl 1 "Conditional expense out-of-school" 2 "Conditional amount of quality time"
label values outcome_num outcome_lbl

cap label drop rur_lbl
label define rur_lbl 0 "Urban" 1 "Rural"
label values ruralhk rur_lbl

* Convert to percent change
gen double pc  = 100*(exp(ame)-1)
gen double pcl = 100*(exp(ll)-1)
gen double pcu = 100*(exp(ul)-1)
gen str12 pc_label = string(pc, "%9.1f") + "%"

gen double outcome_pos = outcome_num
replace outcome_pos = outcome_num - 0.12 if ruralhk == 0
replace outcome_pos = outcome_num + 0.12 if ruralhk == 1

twoway ///
    (rcap pcl pcu outcome_pos if ruralhk==0, horizontal lcolor(stblue)) ///
    (scatter outcome_pos pc if ruralhk==0, mcolor(stblue) msymbol(D) msize(small) ///
        mlabel(pc_label) mlabcolor(stblue) mlabpos(6) mlabsize(small)) ///
    (rcap pcl pcu outcome_pos if ruralhk==1, horizontal lcolor(stred)) ///
    (scatter outcome_pos pc if ruralhk==1, mcolor(stred) msymbol(O) msize(small) ///
        mlabel(pc_label) mlabcolor(stred) mlabpos(6) mlabsize(small)), ///
    xline(0, lcolor(stred) lpattern(dash)) ///
    xtitle("Percent change in investment amount (conditional on investing)", size(small)) ///
    ytitle("") ///
    legend(order(2 "Urban" 4 "Rural") pos(4) ring(0) cols(1)) ///
    graphregion(color(white)) plotregion(margin(zero)) ///
    ylabel(1 "Conditional expense out-of-school" 2 "Conditional amount of quality time", ///
           angle(0) labsize(small) nogrid) ///
    yscale(range(0.5 2.5)) ///
    xscale(range(-60 30)) ///
    ymtick(##2)



//==============================================================================
// Figure 5: Predicted probability by parental co-residence (stlb_3c)
//==============================================================================
local outcomes_prob outeduinv_d time_d

tempfile marg_stlb
postfile pf5 int outcome_num byte stlb_group byte retmig_stat ///
    double margin se ll ul using "`marg_stlb'", replace

local i = 0
foreach y of local outcomes_prob {
    local ++i

    foreach g of numlist 1 2 3 {

        quietly mi estimate, esampvaryok dots: ///
            logit `y' i.retmig c.age i.ruralhk i.ruralloc i.male i.onlychd i.acperf i.feducg i.meducg i.fjobcg i.mjobcg i.ecosts i.paexp if stlb_3c == `g' ///
            [pweight = combo_wt], vce(robust)

        quietly mimrgns, over(retmig) predict(pr) esampvaryok

        matrix T = r(table)

        * Columns: 1 = retmig==0, 2 = retmig==1 (typical)
        foreach r_stat in 0 1 {
            local cidx = cond(`r_stat'==0, 1, 2)

            scalar m  = T[rownumb(T,"b"),  `cidx']
            scalar se = T[rownumb(T,"se"), `cidx']
            scalar ll = T[rownumb(T,"ll"), `cidx']
            scalar ul = T[rownumb(T,"ul"), `cidx']

            post pf5 (`i') (`g') (`r_stat') (m) (se) (ll) (ul)
        }
    }
}
postclose pf5

use "`marg_stlb'", clear

* Vertical spacing for the two outcomes
gen double outcome_center = outcome_num * 9

* Group spacing
gen double base_y = .
replace base_y = outcome_center - 1.5 if stlb_group == 1
replace base_y = outcome_center       if stlb_group == 2
replace base_y = outcome_center + 1.5 if stlb_group == 3

* Offset for retmig status so markers do not overlap
gen double plot_y = base_y
replace plot_y = base_y + 0.25 if retmig_stat == 0   // Migrant children (retmig==0)
replace plot_y = base_y - 0.25 if retmig_stat == 1   // Returned children (retmig==1)

* Left axis (outcomes)
local ylab_left ///
    9  "Pr(out-of-school spending)" ///
    18 "Pr(time investment)"

* Right axis (group labels repeated for each outcome block)
local ylab_right ///
    7.5  "Two parental figures" 9  "One parental figure" 10.5 "No parental figure" ///
    16.5 "Two parental figures" 18 "One parental figure" 19.5 "No parental figure"

twoway ///
    (rcap ul ll plot_y if retmig_stat==0, horizontal lcolor(stblue%50)) ///
    (rcap ul ll plot_y if retmig_stat==1, horizontal lcolor(stred%50)) ///
    (scatter plot_y margin if retmig_stat==0, mcolor(stblue) msymbol(Oh) msize(small)) ///
    (scatter plot_y margin if retmig_stat==1, mcolor(stred)  msymbol(D)  msize(small)) ///
    (scatter plot_y margin, msymbol(none) yaxis(2)), ///
    xtitle("Predicted probability") ytitle("") ///
    ylabel(`ylab_left',  axis(1) noticks angle(0) labsize(small)) ///
    ylabel(`ylab_right', axis(2) noticks angle(0) labsize(vsmall) labcolor(gs8)) ///
    ytitle("", axis(2)) ///
    legend(order(3 "Migrant children" 4 "Returned children") pos(6) cols(2)) ///
    graphregion(color(white) margin(l+1 r+1)) ///
    plotregion(margin(medium)) ///
    xscale(range(0 1)) ///
    xsize(9) ysize(7) ///
    yscale(axis(1) range(5 22)) ///
    yscale(axis(2) range(5 22))
