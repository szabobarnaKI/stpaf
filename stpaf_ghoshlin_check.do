* stpaf_ghoshlin_check.do -- compatibility checks of stpaf with data prepared by ghoshlin
* Needs stpaf.ado, ghoshlin.ado and ghoshlin_example.dta (961 subjects; installed with ghoshlin) on the
* adopath or in the current folder, and aiworkflow (awtest):
*   net install aiworkflow, from("https://raw.githubusercontent.com/szabobarnaKI/aiworkflow/main/")
* Expected time: a few minutes; the bootstrap of G5 runs only if global GL_BOOT holds the number of
* replications (200 takes much longer).
*
*  G1 Ghosh-Lin data, vce(cluster ID): E = weighted observed events, N_clust = subjects
*  G2 analytic case: PAF among the exposed = 1 - exp(-b)
*  G3 cluster(): equals vce(cluster ID); guard after vce(robust); 50 coarser clusters use the
*     jackknife by default; missing values are refused
*  G4 influence function vs jackknife; warm vs cold start; cluster(ID) after vce(robust)
*  G5 bootstrap with ghoshlin weights fixed vs ghoshlin rerun in every replicate (optional)
*  G6 string ID gives the same results
*  G7 fweights: default expansion (repid) = manually expanded data; noexpandfw gives the same PAF
*  G8 maxevents(1) (Fine-Gray data): E = observed cardiovascular deaths
*  G9 censstrata() (ghoshlin 1.4): E and the analytic case
*  G10 mi set data: ghoshlin, mi estimate: stcox and stpaf = each completed data set handled
*     separately, combined by hand
*  G11 the two Ghosh-Lin examples of the stpaf help file

version 19
set more off

global GL_ST   "failure(events == 1, 2, 3) exit(time .)"
global GL_GL   `"failure("inlist(events,1,3)") competing("inlist(events,1,2)") keep(age sex diabetes)"'
global GL_MOD  "i.diabetes age i.sex"

* makes frame gl (transformed data) and leaves the original data in frame orig
capture program drop gl_setup
program define gl_setup
    capture frame drop orig
    capture frame drop gl
    capture frame drop work
    frame create orig
    frame orig: sysuse ghoshlin_example, clear
    frame copy orig work, replace
    frame work {
        stset fup_days, id(ID) $GL_ST
        ghoshlin, $GL_GL frame(gl, replace)
    }
end

* checks r(E) and r(N_clust) of the last stpaf in the current frame; arguments: E and G
capture program drop gl_obs
program define gl_obs
    args E G
    tempvar tag
    quietly summarize event [iw = weight_c] if e(sample), meanonly
    assert reldif(`E', r(sum)) < 1e-8
    quietly egen byte `tag' = tag(ID) if e(sample)
    quietly count if `tag' == 1
    assert `G' == r(N)
end

* ---------------------------------------------------------------- G1
capture program drop g1
program define g1
    gl_setup
    frame gl {
        quietly stcox $GL_MOD, vce(cluster ID) breslow
        stpaf, eliminate(diabetes)
        scalar GL_paf = r(paf)
        scalar GL_se  = r(se)
        scalar GL_G   = r(N_clust)
        assert "`r(vce)'" == "if"
        local E = r(E)
        local G = r(N_clust)
        gl_obs `E' `G'
    }
    assert GL_G == 961
    * four-decimal results recorded with stpaf 0.4.0 and ghoshlin 1.3
    assert abs(GL_paf + 0.0177) < 6e-5
    assert abs(GL_se - 0.0178) < 6e-5
    global S_NOTE "paf=`=string(GL_paf, "%9.6f")' se=`=string(GL_se, "%9.6f")' E=`E'"
end

* ---------------------------------------------------------------- G2
capture program drop g2
program define g2
    frame gl {
        quietly stcox $GL_MOD, vce(cluster ID) breslow
        local bd = _b[1.diabetes]
        quietly stpaf if diabetes == 1, eliminate(diabetes)
        assert reldif(r(paf), 1 - exp(-`bd')) < 1e-8
    }
end

* ---------------------------------------------------------------- G3
capture program drop g3
program define g3
    frame gl {
        quietly stcox $GL_MOD, vce(cluster ID) breslow
        quietly stpaf, eliminate(diabetes) cluster(ID)
        assert reldif(r(paf), GL_paf) < 1e-10 & reldif(r(se), GL_se) < 1e-10
        assert "`r(clustvar)'" == "ID"
        * vce(robust): no e(clustvar) and no stset id -> stpaf must stop
        quietly stcox $GL_MOD, vce(robust) breslow
        capture stpaf, eliminate(diabetes)
        assert _rc == 459
        quietly stpaf, eliminate(diabetes) cluster(ID)
        assert reldif(r(paf), GL_paf) < 1e-10 & reldif(r(se), GL_se) < 1e-10
        assert r(N_clust) == GL_G
        * 50 clusters: the jackknife is the default
        capture drop _grp
        gen int _grp = mod(ID, 50)
        quietly stpaf, eliminate(diabetes) cluster(_grp) vce(if)
        assert r(N_clust) == 50 & "`r(vce)'" == "if"
        quietly stpaf, eliminate(diabetes) cluster(_grp)
        assert r(N_clust) == 50 & "`r(vce)'" == "jackknife" & "`r(jk_method)'" == "newton"
        * a missing cluster value in the estimation sample is refused
        quietly replace _grp = . if e(sample) & sum(e(sample)) == 1
        capture stpaf, eliminate(diabetes) cluster(_grp)
        assert _rc == 459
        drop _grp
    }
end

* ---------------------------------------------------------------- G4
capture program drop g4
program define g4
    frame gl {
        quietly stcox $GL_MOD, vce(cluster ID) breslow
        quietly stpaf, eliminate(diabetes) vce(jackknife)
        scalar GL_jk = r(se)
        assert "`r(jk_method)'" == "newton"
        assert reldif(r(paf), GL_paf) < 1e-10
        quietly stpaf, eliminate(diabetes) vce(jackknife) nowarm
        assert reldif(r(se), GL_jk) < 1e-9
        quietly stcox $GL_MOD, vce(robust) breslow
        quietly stpaf, eliminate(diabetes) cluster(ID) vce(jackknife)
        assert reldif(r(se), GL_jk) < 1e-8
    }
    assert inrange(GL_se/GL_jk, 0.85, 1.15)
    assert abs(GL_jk - 0.0180) < 6e-5      // recorded with stpaf 0.4.0 (also from stcox refits, 0.3.1)
    global S_NOTE "se_jk=`=string(GL_jk, "%9.6f")'"
end

* ---------------------------------------------------------------- G5 (optional)
capture program drop g5
program define g5
    if "$GL_BOOT" == "" {
        global S_NOTE "bootstrap skipped (global GL_BOOT not set)"
        exit
    }
    tempname pf
    tempfile bs
    postfile `pf' double(paf_fixed paf_full) using `bs'
    set seed 20261102
    forvalues r = 1/$GL_BOOT {
        frame copy gl bsf, replace
        frame bsf {
            quietly bsample, cluster(ID) idcluster(newid)
            quietly stset tstop [pw = weight_c], failure(event) enter(tstart)
            quietly stcox $GL_MOD, vce(cluster newid) breslow
            quietly stpaf, eliminate(diabetes)
            local a = r(paf)
        }
        frame copy orig bso, replace
        frame bso {
            quietly bsample, cluster(ID) idcluster(newid)
            quietly stset fup_days, id(newid) $GL_ST
            quietly ghoshlin, $GL_GL frame(bsgl, replace)
        }
        frame bsgl {
            quietly stcox $GL_MOD, vce(cluster newid) breslow
            quietly stpaf, eliminate(diabetes)
            local b = r(paf)
        }
        post `pf' (`a') (`b')
    }
    postclose `pf'
    capture frame drop bsres
    frame create bsres
    frame bsres {
        use `bs', clear
        quietly summarize paf_fixed
        local sefx = r(sd)
        quietly summarize paf_full
        local sefu = r(sd)
    }
    di as txt "SE: IF " %7.4f GL_se "; bootstrap, weights fixed " %7.4f `sefx' "; ghoshlin rerun " %7.4f `sefu'
    assert inrange(GL_se/`sefx', 0.85, 1.15)
end

* ---------------------------------------------------------------- G6
capture program drop g6
program define g6
    frame copy orig work, replace
    frame work {
        quietly tostring ID, replace format(%05.0f)
        quietly stset fup_days, id(ID) $GL_ST
        quietly ghoshlin, $GL_GL frame(gls, replace)
    }
    frame gls {
        quietly stcox $GL_MOD, vce(cluster ID) breslow
        quietly stpaf, eliminate(diabetes)
        assert reldif(r(paf), GL_paf) < 1e-8 & reldif(r(se), GL_se) < 1e-8
        quietly stpaf, eliminate(diabetes) vce(jackknife)
        assert reldif(r(se), GL_jk) < 1e-8
    }
    frame drop gls
end

* ---------------------------------------------------------------- G7
capture program drop g7
program define g7
    * default: ghoshlin expands into repid
    frame copy orig work, replace
    frame work {
        gen byte fw = 1 + mod(ID, 3)
        quietly stset fup_days [fw = fw], id(ID) $GL_ST
        quietly ghoshlin, $GL_GL frame(glfa, replace)
    }
    frame glfa {
        quietly stcox $GL_MOD, vce(cluster repid) breslow
        quietly stpaf, eliminate(diabetes)
        scalar GL_pa = r(paf)
        scalar GL_sa = r(se)
    }
    * the original data expanded by hand
    frame copy orig work, replace
    frame work {
        gen byte fw = 1 + mod(ID, 3)
        gen long _o = _n
        quietly expand fw
        bysort _o: gen int _copy = _n
        egen long newid = group(ID _copy)
        quietly stset fup_days, id(newid) $GL_ST
        quietly ghoshlin, $GL_GL frame(glfb, replace)
    }
    frame glfb {
        quietly stcox $GL_MOD, vce(cluster newid) breslow
        quietly stpaf, eliminate(diabetes)
        assert reldif(r(paf), GL_pa) < 1e-8 & reldif(r(se), GL_sa) < 1e-8
    }
    * noexpandfw
    frame copy orig work, replace
    frame work {
        gen byte fw = 1 + mod(ID, 3)
        quietly stset fup_days [fw = fw], id(ID) $GL_ST
        quietly ghoshlin, $GL_GL frame(glfc, replace) noexpandfw
    }
    frame glfc {
        quietly stcox $GL_MOD, vce(cluster ID) breslow
        quietly stpaf, eliminate(diabetes)
        assert reldif(r(paf), GL_pa) < 1e-8
        scalar GL_sc = r(se)
    }
    foreach f in glfa glfb glfc {
        frame drop `f'
    }
    * recorded with stpaf 0.4.0 and ghoshlin 1.3
    assert abs(GL_pa + 0.0191) < 6e-5 & abs(GL_sa - 0.0125) < 6e-5 & abs(GL_sc - 0.0189) < 6e-5
end

* ---------------------------------------------------------------- G8
capture program drop g8
program define g8
    frame copy orig work, replace
    frame work {
        quietly stset fup_days, id(ID) failure(events == 1, 2) exit(time .)
        quietly ghoshlin, failure("events==1") competing("events==2") keep(age sex diabetes) ///
            maxevents(1) frame(glfg, replace)
    }
    frame glfg {
        quietly stcox $GL_MOD, vce(cluster ID) breslow
        stpaf, eliminate(diabetes)
        local paf = r(paf)
        local se  = r(se)
        local E   = r(E)
        local G   = r(N_clust)
        gl_obs `E' `G'
    }
    frame drop glfg
    * recorded with stpaf 0.4.0 and ghoshlin 1.3
    assert reldif(`E', 192) < 1e-8
    assert abs(`paf' + 0.0176) < 6e-5 & abs(`se' - 0.0269) < 6e-5
end

* ---------------------------------------------------------------- G9
capture program drop g9
program define g9
    frame copy orig work, replace
    frame work {
        quietly stset fup_days, id(ID) $GL_ST
        quietly ghoshlin, $GL_GL censstrata(sex) frame(glcs, replace)
    }
    frame glcs {
        quietly stcox $GL_MOD, vce(cluster ID) breslow
        local bd = _b[1.diabetes]
        stpaf, eliminate(diabetes)
        local paf = r(paf)
        local E = r(E)
        local G = r(N_clust)
        gl_obs `E' `G'
        quietly stpaf if diabetes == 1, eliminate(diabetes)
        assert reldif(r(paf), 1 - exp(-`bd')) < 1e-8
    }
    frame drop glcs
    global S_NOTE "paf=`=string(`paf', "%9.6f")'"
end

* ---------------------------------------------------------------- G10
* diabetes is made missing in every 10th subject and imputed (M = 3) by a draw per subject
capture program drop gl_mkmi
program define gl_mkmi
    quietly {
        gen long _row = _n
        expand 4
        bysort _row: gen byte _m = _n - 1
        set seed 20261226
        gen double _u = runiform()
        bysort _m ID (_row): replace _u = _u[1]
        replace diabetes = cond(_m == 0, ., _u < 0.25) if mod(ID, 10) == 0
        drop _u
    }
end

capture program drop g10
program define g10
    frame copy orig work, replace
    frame work {
        gl_mkmi
        frame copy work mimp, replace
        quietly mi import flong, m(_m) id(_row) imputed(diabetes) clear
        quietly mi stset fup_days, id(ID) $GL_ST
        ghoshlin, $GL_GL frame(glmi, replace)
    }
    frame glmi {
        mi estimate: stcox $GL_MOD, vce(cluster ID) breslow
        stpaf, eliminate(diabetes)
        assert r(M) == 3 & r(N_clust) == 961
        scalar GL_pm = r(paf)
        tempname PM
        matrix `PM' = r(paf_mi)
    }
    * every completed data set on its own, without mi
    scalar GL_q = 0
    forvalues m = 1/3 {
        frame copy mimp work, replace
        frame work {
            quietly keep if _m == `m'
            quietly stset fup_days, id(ID) $GL_ST
            quietly ghoshlin, $GL_GL frame(gl1, replace)
        }
        frame gl1 {
            quietly stcox $GL_MOD, vce(cluster ID) breslow
            quietly stpaf, eliminate(diabetes)
            di as txt "imputation `m': " as res %12.9f r(paf) %14.9f `PM'[`m', 1]
            assert reldif(r(paf), `PM'[`m', 1]) < 1e-7
            scalar GL_q = GL_q + ln(1 - r(paf))/3
        }
    }
    assert reldif(GL_pm, 1 - exp(GL_q)) < 1e-7
    foreach f in glmi gl1 mimp {
        frame drop `f'
    }
    global S_NOTE "paf=`=string(GL_pm, "%9.6f")'"
end

* ---------------------------------------------------------------- G11
capture program drop g11
program define g11
    capture frame drop exo
    capture frame drop transformed
    frame create exo
    frame exo {
        sysuse ghoshlin_example, clear
        stset fup_days, id(ID) failure(events == 1, 2, 3) exit(time .)
        ghoshlin, failure("inlist(events,1,3)") competing("inlist(events,1,2)") keep(age sex diabetes) frame(transformed,replace)
    }
    frame transformed {
        stcox c.age i.sex i.diabetes, vce(cluster ID) breslow
        stpaf, eliminate(diabetes) horizon(365 730)
        local p1 = r(paf)
        local s1 = r(se)
        stcox c.age i.sex i.diabetes, breslow
        stpaf, eliminate(diabetes) horizon(365 730) cluster(ID)
        assert reldif(r(paf), `p1') < 1e-10 & reldif(r(se), `s1') < 1e-10
    }
    frame drop exo
    frame drop transformed
end

awtest begin stpaf_ghoshlin
which stpaf
which ghoshlin
findfile stpaf.ado
findfile ghoshlin.ado
forvalues i = 1/11 {
    awtest run G`i' g`i'
}
awtest end
