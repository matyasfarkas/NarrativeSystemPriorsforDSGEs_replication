/*
 * sw07_tvprstar.mod
 * -------------------------------------------------------------------------
 * Dynare port of the Julia "Smets_Wouters_2007_tvprstar" specification
 * (sw07_tvprstar_model.jl + run_rstar_hmc.jl), the r* / natural-rate NSP.
 *
 * Base = Smets_Wouters_2007_45.mod. Additions:
 *   (A) rstar : a time-varying natural-rate WEDGE, AR(1) with persistence
 *       crhorstar (FIXED at 0.99) and innovation-sd z_rstar (ESTIMATED). It
 *       enters the four real-rate terms (flex + sticky consumption Euler and
 *       value-of-capital equations) with a "+" wherever the real rate enters
 *       with a "-": the effective real rate the household faces is (r - E pi - rstar).
 *   (B) Two-observable interest-rate split (robs, robs_shadow) so the shadow
 *       rate enters with a TIME-VARYING soft measurement error only at the ELB
 *       quarters, reproducing the Julia me_sd = 0.30 soft observable.
 *   (C) rstarobs : convenience observation of rstar. Declared but NOT in varobs
 *       (there is no external r* data series to fit; the external path enters
 *       ONLY through the anchor in sw07_tvprstar_prior_restrictions.m).
 *
 * The Gaussian ANCHOR that pulls smoothed rstar toward the imported
 * Farkas-Jakab-Linde path lives in sw07_tvprstar_prior_restrictions.m
 * (system-prior mechanism), NOT here.
 *
 * DATA:  usmodel_data_rstar_shadow_covidmissing.mat  (build with
 *        make_rstar_shadow_data.m). Sample 1966Q1-2025Q4 via first_obs=75
 *        (raw file starts 1947Q3; index 75 = 1966Q1). 2020Q1-Q3 missing.
 *
 * Copyright 2026 Z. Jakab and M. Farkas (port); base file (C) Smets/Wouters,
 * updates by J. Pfeifer.
 * -------------------------------------------------------------------------
 */

var labobs robs robs_shadow pinfobs dy dc dinve dwobs ewma epinfma
    zcapf rkf kf pkf cf invef yf labf wf rrf mc zcap rk k pk c inve y lab
    pinf w r a b g qs ms spinf sw kpf kp
    rstar rstarobs ;

varexo ea eb eg eqs em epinf ew
    erstar        // r* wedge innovation
    e_me_shadow ; // iid measurement-error shock for the soft shadow observable

parameters curvw cgy curvp constelab constepinf constebeta cmaw cmap calfa
    czcap csadjcost ctou csigma chabb ccs cinvs cfc cindw cprobw cindp cprobp
    csigl clandaw crdpi crpi crdy cry crr crhoa crhoas crhob crhog crhols
    crhoqs crhoms crhopinf crhow ctrend cg
    crhorstar z_rstar me_sd_shadow ;

// fixed parameters
ctou=.025;
clandaw=1.5;
cg=0.18;
curvp=10;
curvw=10;

// unused parameters inherited from the base SW07 declaration (assigned to
// suppress "no value" warnings; they appear in no equation).
ccs=0; cinvs=0; crdpi=0; crhoas=1; crhols=0.99;

// estimated parameters initialisation (baseline-extended mode; see estimated_params)
calfa=.24;
csigma=1.5;
cfc=1.5;
cgy=0.51;
csadjcost= 6.0144;
chabb=    0.6361;
cprobw=   0.8087;
csigl=    1.9423;
cprobp=   0.6;
cindw=    0.3243;
cindp=    0.47;
czcap=    0.2696;
crpi=     1.488;
crr=      0.8762;
cry=      0.0593;
crdy=     0.2347;
crhoa=    0.9977;
crhob=    0.5799;
crhog=    0.9957;
crhols=   0.9928;
crhoqs=   0.7165;
crhoas=1;
crhoms=0;
crhopinf=0;
crhow=0;
cmap = 0;
cmaw  = 0;
constelab=0;
constepinf=0.7;
constebeta=0.7420;
ctrend=0.3982;

// r* wedge parameters
crhorstar   = 0.99;   // FIXED (matches Julia CRHORSTAR_FIXED); NOT estimated
z_rstar     = 0.05;   // estimated innovation sd (warm start = Julia toy-best 0.05)

// soft-observable ME sd for robs_shadow (FIXED = headline 0.30). Enters via a
// scaled iid shock so it is time-varying-by-construction (only where
// robs_shadow is observed, i.e. the ELB quarters).
me_sd_shadow = 0.30;

model(linear);
#cpie=1+constepinf/100;
#cgamma=1+ctrend/100 ;
#cbeta=1/(1+constebeta/100);
#clandap=cfc;
#cbetabar=cbeta*cgamma^(-csigma);
#cr=cpie/(cbeta*cgamma^(-csigma));
#crk=(cbeta^(-1))*(cgamma^csigma) - (1-ctou);
#cw = (calfa^calfa*(1-calfa)^(1-calfa)/(clandap*crk^calfa))^(1/(1-calfa));
#cikbar=(1-(1-ctou)/cgamma);
#cik=(1-(1-ctou)/cgamma)*cgamma;
#clk=((1-calfa)/calfa)*(crk/cw);
#cky=cfc*(clk)^(calfa-1);
#ciy=cik*cky;
#ccy=1-cg-cik*cky;
#crkky=crk*cky;
#cwhlc=(1/clandaw)*(1-calfa)/calfa*crk*cky/ccy;
#cwly=1-crk*cky;
#conster=(cr-1)*100;

// ---- flexible economy ----
          0*(1-calfa)*a + 1*a =  calfa*rkf+(1-calfa)*(wf)  ;
	      zcapf =  (1/(czcap/(1-czcap)))* rkf  ;
	      rkf =  (wf)+labf-kf ;
	      kf =  kpf(-1)+zcapf ;
	      invef = (1/(1+cbetabar*cgamma))* (  invef(-1) + cbetabar*cgamma*invef(1)+(1/(cgamma^2*csadjcost))*pkf ) +qs ;
          // r* WEDGE: -rrf -> -(rrf - rstar)
          pkf = -(rrf-rstar)-0*b+(1/((1-chabb/cgamma)/(csigma*(1+chabb/cgamma))))*b +(crk/(crk+(1-ctou)))*rkf(1) +  ((1-ctou)/(crk+(1-ctou)))*pkf(1) ;
          // r* WEDGE: -rrf -> -(rrf - rstar)
	      cf = (chabb/cgamma)/(1+chabb/cgamma)*cf(-1) + (1/(1+chabb/cgamma))*cf(+1) +((csigma-1)*cwhlc/(csigma*(1+chabb/cgamma)))*(labf-labf(+1)) - (1-chabb/cgamma)/(csigma*(1+chabb/cgamma))*((rrf-rstar)+0*b) + b ;
	      yf = ccy*cf+ciy*invef+g  +  crkky*zcapf ;
          yf = cfc*( calfa*kf+(1-calfa)*labf +a );
	      wf = csigl*labf 	+(1/(1-chabb/cgamma))*cf - (chabb/cgamma)/(1-chabb/cgamma)*cf(-1) ;
	      kpf =  (1-cikbar)*kpf(-1)+(cikbar)*invef + (cikbar)*(cgamma^2*csadjcost)*qs ;

// ---- sticky price - wage economy ----
	      mc =  calfa*rk+(1-calfa)*(w) - 1*a - 0*(1-calfa)*a ;
          zcap =  (1/(czcap/(1-czcap)))* rk ;
	      rk =  w+lab-k ;
	      k =  kp(-1)+zcap ;
	      inve = (1/(1+cbetabar*cgamma))* (inve(-1) + cbetabar*cgamma*inve(1)+(1/(cgamma^2*csadjcost))*pk ) +qs ;
          // r* WEDGE: -r+pinf(1) -> -(r - pinf(1) - rstar)
          pk = -(r-pinf(1)-rstar)-0*b
                + (1/((1-chabb/cgamma)/(csigma*(1+chabb/cgamma))))*b
                + (crk/(crk+(1-ctou)))*rk(1)
                + ((1-ctou)/(crk+(1-ctou)))*pk(1) ;
          // r* WEDGE: -(r - pinf(+1)) -> -(r - pinf(+1) - rstar)
	      c = (chabb/cgamma)/(1+chabb/cgamma)*c(-1)
                + (1/(1+chabb/cgamma))*c(+1)
                +((csigma-1)*cwhlc/(csigma*(1+chabb/cgamma)))*(lab-lab(+1))
                - (1-chabb/cgamma)/(csigma*(1+chabb/cgamma))*((r-pinf(+1)-rstar) + 0*b) +b ;
          y = ccy*c+ciy*inve+g  +  1*crkky*zcap ;
	      y = cfc*( calfa*k+(1-calfa)*lab +a );
	      pinf =  (1/(1+cbetabar*cgamma*cindp)) * ( cbetabar*cgamma*pinf(1) +cindp*pinf(-1)
               +((1-cprobp)*(1-cbetabar*cgamma*cprobp)/cprobp)/((cfc-1)*curvp+1)*(mc)  )  + spinf ;
          w =  (1/(1+cbetabar*cgamma))*w(-1)
               +(cbetabar*cgamma/(1+cbetabar*cgamma))*w(1)
               +(cindw/(1+cbetabar*cgamma))*pinf(-1)
               -(1+cbetabar*cgamma*cindw)/(1+cbetabar*cgamma)*pinf
               +(cbetabar*cgamma)/(1+cbetabar*cgamma)*pinf(1)
               +(1-cprobw)*(1-cbetabar*cgamma*cprobw)/((1+cbetabar*cgamma)*cprobw)*(1/((clandaw-1)*curvw+1))*
               (csigl*lab + (1/(1-chabb/cgamma))*c - ((chabb/cgamma)/(1-chabb/cgamma))*c(-1) -w)
               + 1*sw ;
	      r =  crpi*(1-crr)*pinf
               +cry*(1-crr)*(y-yf)
               +crdy*(y-yf-y(-1)+yf(-1))
               +crr*r(-1)
               +ms  ;
	      a = crhoa*a(-1)  + ea;
	      b = crhob*b(-1) + eb;
	      g = crhog*(g(-1)) + eg + cgy*ea;
          qs = crhoqs*qs(-1) + eqs;
	      ms = crhoms*ms(-1) + em;
	      spinf = crhopinf*spinf(-1) + epinfma - cmap*epinfma(-1);
	          epinfma=epinf;
	      sw = crhow*sw(-1) + ewma - cmaw*ewma(-1) ;
	          ewma=ew;
	      kp =  (1-cikbar)*kp(-1)+cikbar*inve + cikbar*cgamma^2*csadjcost*qs ;

          // r* wedge law of motion (AR(1), matches Julia rstar[0] = crhorstar*rstar[-1] + z_rstar*erstar).
          // erstar is a UNIT-variance iid shock; the estimated drift scale is z_rstar
          // (a model parameter). This keeps z_rstar at xparam1 position 37, matching
          // the Julia 37-vector layout (7 stderrs + 29 structurals + z_rstar).
          rstar = crhorstar*rstar(-1) + z_rstar*erstar ;

// ---- measurement equations ----
dy=y-y(-1)+ctrend;
dc=c-c(-1)+ctrend;
dinve=inve-inve(-1)+ctrend;
dwobs=w-w(-1)+ctrend;
pinfobs = 1*(pinf) + constepinf;
// interest-rate split. Both carry the SAME model rate r + conster; the shadow
// leg additionally carries a fixed measurement error me_sd_shadow*e_me_shadow.
// In the data, exactly one of {robs, robs_shadow} is observed each quarter, so
// the effective 7-obs innovation matches Julia; the ELB-quarter rows get the
// extra me_sd_shadow^2 variance -- the Julia soft observable.
robs        =    1*(r) + conster;
robs_shadow =    1*(r) + conster + me_sd_shadow*e_me_shadow ;
labobs = lab + constelab;

// r* observation (convenience only; NOT in varobs)
rstarobs = rstar;

end;

steady_state_model;
dy=ctrend;
dc=ctrend;
dinve=ctrend;
dwobs=ctrend;
pinfobs = constepinf;
robs = (((1+constepinf/100)/((1/(1+constebeta/100))*(1+ctrend/100)^(-csigma)))-1)*100;
robs_shadow = robs;
labobs = constelab;
rstar = 0;
rstarobs = 0;
end;

shocks;
var ea;        stderr 0.4618;
var eb;        stderr 1.8513;
var eg;        stderr 0.6090;
var eqs;       stderr 0.6017;
var em;        stderr 0.2397;
var epinf;     stderr 0.1455;
var ew;        stderr 0.2089;
var erstar;    stderr 1;        // UNIT variance; drift scale is the estimated z_rstar in the rstar equation
var e_me_shadow; stderr 1;       // UNIT variance; scaling is via me_sd_shadow in the obs eq
end;

estimated_params;
// PARAM NAME, INITVAL, LB, UB, PRIOR_SHAPE, PRIOR_P1, PRIOR_P2, PRIOR_P3, PRIOR_P4
// ---- 36 standard SW07 params, order matches Julia estimated_parameter_names() ----
stderr ea,      0.4618, 0.01,   3,      INV_GAMMA_PDF, 0.1, 2;
stderr eb,      1.8513, 0.025,  5,      INV_GAMMA_PDF, 0.1, 2;
stderr eg,      0.6090, 0.01,   3,      INV_GAMMA_PDF, 0.1, 2;
stderr eqs,     0.6017, 0.01,   3,      INV_GAMMA_PDF, 0.1, 2;
stderr em,      0.2397, 0.01,   3,      INV_GAMMA_PDF, 0.1, 2;
stderr epinf,   0.1455, 0.01,   3,      INV_GAMMA_PDF, 0.1, 2;
stderr ew,      0.2089, 0.01,   3,      INV_GAMMA_PDF, 0.1, 2;
crhoa,          0.9977, 0.01,   0.9999, BETA_PDF,      0.5, 0.20;
crhob,          0.5799, 0.01,   0.9999, BETA_PDF,      0.5, 0.20;
crhog,          0.9957, 0.01,   0.9999, BETA_PDF,      0.5, 0.20;
crhoqs,         0.7165, 0.01,   0.9999, BETA_PDF,      0.5, 0.20;
crhoms,         0.01,   0.01,   0.9999, BETA_PDF,      0.5, 0.20;
crhopinf,       0.01,   0.01,   0.9999, BETA_PDF,      0.5, 0.20;
crhow,          0.01,   0.001,  0.9999, BETA_PDF,      0.5, 0.20;
cmap,           0.01,   0.01,   0.9999, BETA_PDF,      0.5, 0.2;
cmaw,           0.01,   0.01,   0.9999, BETA_PDF,      0.5, 0.2;
csadjcost,      6.0144, 2,      15,     NORMAL_PDF,    4,   1.5;
csigma,         1.5,    0.25,   3,      NORMAL_PDF,    1.50, 0.375;
chabb,          0.6361, 0.001,  0.99,   BETA_PDF,      0.7, 0.1;
cprobw,         0.8087, 0.3,    0.95,   BETA_PDF,      0.5, 0.1;
csigl,          1.9423, 0.25,   10,     NORMAL_PDF,    2,   0.75;
cprobp,         0.6,    0.5,    0.95,   BETA_PDF,      0.5, 0.10;
cindw,          0.3243, 0.01,   0.99,   BETA_PDF,      0.5, 0.15;
cindp,          0.47,   0.01,   0.99,   BETA_PDF,      0.5, 0.15;
czcap,          0.2696, 0.01,   1,      BETA_PDF,      0.5, 0.15;
cfc,            1.5,    1.0,    3,      NORMAL_PDF,    1.25, 0.125;
crpi,           1.488,  1.0,    3,      NORMAL_PDF,    1.5, 0.25;
crr,            0.8762, 0.5,    0.975,  BETA_PDF,      0.75, 0.10;
cry,            0.0593, 0.001,  0.5,    NORMAL_PDF,    0.125, 0.05;
crdy,           0.2347, 0.001,  0.5,    NORMAL_PDF,    0.125, 0.05;
constepinf,     0.7,    0.1,    2.0,    GAMMA_PDF,     0.625, 0.1;
constebeta,     0.7420, 0.01,   2.0,    GAMMA_PDF,     0.25, 0.1;
constelab,      0.0,    -10.0,  10.0,   NORMAL_PDF,    0.0, 2.0;
ctrend,         0.3982, 0.1,    0.8,    NORMAL_PDF,    0.4, 0.10;
cgy,            0.51,   0.01,   2.0,    NORMAL_PDF,    0.5, 0.25;
calfa,          0.24,   0.01,   1.0,    NORMAL_PDF,    0.3, 0.05;
// ---- r* wedge drift scale z_rstar (37th estimated param, LAST in xparam1) ----
// Estimated as a MODEL PARAMETER (not a shock stderr) so it lands at position 37,
// matching the Julia 37-vector layout. Julia prior:
// InverseGamma(mu=0.10, sd=0.05, lb=0.01, ub=0.5).
z_rstar,        0.05,   0.01,   0.5,    INV_GAMMA_PDF, 0.10, 0.05;
end;
// NOTE: crhorstar and me_sd_shadow are FIXED (not listed above).
// The INV_GAMMA_PDF (P1,P2) here are (mean, sd), matching MacroModelling's
// InverseGamma(mu, sigma, lb, ub, mu-sigma=true). z_rstar uses (0.10, 0.05).
// LEVEL CAVEAT: Turing/MacroModelling renormalizes truncated priors over
// [lb,ub]; Dynare's bounds do NOT renormalize. So log-PRIOR LEVELS differ from
// Julia by a fixed constant across all 37 truncated priors. Compare only the
// LOG-LIKELIHOOD and the MODE LOCATION vs Julia -- never the log-prior/log-post
// LEVEL (do not expect Julia's -77.93 / -3012.96).

// -------------------------------------------------------------------------
// SPEC 2 WARM START (anchor-ON estimation). Name-based estimated_params_init set
// to the 36 baseline-extended posterior-mode params
// (sw07_baseline_extended/Output/sw07_baseline_extended_mode.mat) plus
// z_rstar=0.05 (position 37). mode_file NOT used (36 vs 37 count mismatch);
// name-based init is ordering-safe.
// -------------------------------------------------------------------------
estimated_params_init;
stderr ea, 0.63907725449552266;
stderr eb, 0.18156964645131923;
stderr eg, 0.46512825759987092;
stderr eqs, 1.0456615452781814;
stderr em, 0.26375547608933481;
stderr epinf, 0.17608962865598393;
stderr ew, 0.40743594656919108;
crhoa, 0.99617354286095761;
crhob, 0.76952935423031021;
crhog, 0.99972474132126821;
crhoqs, 0.73624068362845474;
crhoms, 0.39820027403352554;
crhopinf, 0.99655757475405382;
crhow, 0.99187039051453196;
cmap, 0.89341461099679631;
cmaw, 0.95760605849016689;
csadjcost, 6.3363578135010039;
csigma, 1.1373279372394651;
chabb, 0.52377377084066323;
cprobw, 0.80753579331530412;
csigl, 2.8769726293128297;
cprobp, 0.72532909384258371;
cindw, 0.50663218580232694;
cindp, 0.24470282477594948;
czcap, 0.14220831494263034;
cfc, 2.0451674680992773;
crpi, 1.8314622959516136;
crr, 0.86847818063123849;
cry, 0.027574536614164983;
crdy, 0.25857494023323607;
constepinf, 0.73281149123866374;
constebeta, 0.45169898626827737;
constelab, 1.2938138448237109;
ctrend, 0.50552162184567706;
cgy, 0.40366675247522216;
calfa, 0.11266060050338118;
z_rstar, 0.05;
end;

varobs dy dc dinve labobs pinfobs dwobs robs robs_shadow;

// -------------------------------------------------------------------------
// Estimation. mode_compute=6 (MCMC-based mode finder), mh_replic=0 (mode only).
// lik_init=2 (Harvey scale 10) is a ROUGH analogue of Julia P0 = 10*I, but the
//   two put 10*I on DIFFERENT variable sets (Dynare state vector vs Julia
//   union(states,observables)), so loglik will differ by O(0.1-few) with rho's
//   near 0.99. For the EXACT-match validation leg use lik_init=1 (unconditional
//   covariance) against a Julia run with initial_covariance=:theoretical.
// presample=6 to match Julia presample_periods=6.
// first_obs=75 -> 1966Q1 (raw file starts 1947Q3).
// The r* anchor enters through the system-prior file (same base name + _prior_restrictions).
// -------------------------------------------------------------------------
// 2026-10-19 s66t variant: prior_trunc=0 (user: all columns prior_trunc=0); warm start from the
// sw07_tvprstar_est_mc6 mode (MF); kernel file = sw07_tvprstar_est_s66t_prior_restrictions.m (passthrough to the
// validated anchor). The _mc6 run had NO matching <fname>_prior_restrictions.m (results: prior_restrictions.status=0).
@#ifndef MC
@#define MC = 0
@#endif
estimation(
    datafile      = usmodel_data_rstar_shadow_covidmissing,
    mode_compute  = @{MC},
@#ifdef MF
    mode_file     = @{MF},
@#endif
@#if MC == 6
    optim         = ('NumberOfMh',2,'ncov-mh',20000,'nscale-mh',200000,'nclimb-mh',20000,'InitialCovarianceMatrix','prior'),
@#endif
    cova_compute  = 1,
    first_obs     = 75,
    presample     = 6,
    lik_init      = 2,
    prior_trunc   = 0,
    mh_replic     = 0,
    nodiagnostic, nograph
) dy dc dinve labobs pinfobs dwobs robs robs_shadow;
