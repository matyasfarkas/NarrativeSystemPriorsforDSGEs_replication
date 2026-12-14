// COMMON-SAMPLE variant (2026-10-13): 1966Q1-2025Q4, COVID 2020Q1-Q3 missing, first_obs=75, presample=4, mode-6 cold.
/*
 * Smets-Wouters (2007) DSGE Model
 * SYSTEM PRIOR: IRF Matching (Christiano-Eichenbaum-Evans style)
 *
 * System prior: the SW07 model IRF to the monetary policy shock should
 * match the IRFs from a sign-restricted Bayesian VAR on the same data.
 * Formally: for each variable v and horizon h,
 *   IRF_DSGE(theta, v, h) ~ N(IRF_VAR(v, h), sigma_v(h))
 *
 * Key theoretical result (Farkas-Jakab 2026):
 *   Since IRFs are deterministic functions of theta (Psi = IRF_DSGE(theta)),
 *   the normalization weight W(theta) = integral p(Psi | theta, eps) p(eps) deps
 *   collapses to W(theta) = 1. No Monte Carlo integration is needed.
 *   This is the NSP generalization of Christiano et al. (2010, 2016).
 *
 * Reference: Christiano, Eichenbaum, Trabandt (2016, JEP)
 *            Andrle & Plasil (2018) -- special case of NSP when W(theta)=1
 *            Farkas & Jakab (2026)
 *
 * Copyright (C) 2007-2013 Frank Smets and Raf Wouters
 * Copyright (C) 2013-15 Johannes Pfeifer
 * Copyright (C) 2026 Z. Jakab and M. Farkas (IRF-NSP modification)
 */

var labobs      ${lHOURS}$      (long_name='log hours worked')
    robs        ${FEDFUNDS}$    (long_name='Federal funds rate')
    pinfobs     ${dlP}$         (long_name='Inflation')
    dy          ${dlGDP}$       (long_name='Output growth rate')
    dc          ${dlCONS}$      (long_name='Consumption growth rate')
    dinve       ${dlINV}$       (long_name='Investment growth rate')
    dw          ${dlWAG}$       (long_name='Wage growth rate')
    ewma        ${\eta^{w,aux}}$ (long_name='Auxiliary wage markup moving average variable')
    epinfma     ${\eta^{p,aux}}$ (long_name='Auxiliary price markup moving average variable')
    zcapf       ${z^{flex}}$    (long_name='Capital utilization rate flex price economy')
    rkf         ${r^{k,flex}}$  (long_name='rental rate of capital flex price economy')
    kf          ${k^{s,flex}}$  (long_name='Capital services flex price economy')
    pkf         ${q^{flex}}$    (long_name='real value of existing capital stock flex price economy')
    cf          ${c^{flex}}$    (long_name='Consumption flex price economy')
    invef       ${i^{flex}}$    (long_name='Investment flex price economy')
    yf          ${y^{flex}}$    (long_name='Output flex price economy')
    labf        ${l^{flex}}$    (long_name='hours worked flex price economy')
    wf          ${w^{flex}}$    (long_name='real wage flex price economy')
    rrf         ${r^{flex}}$    (long_name='real interest rate flex price economy')
    mc          ${\mu_p}$       (long_name='gross price markup')
    zcap        ${z}$           (long_name='Capital utilization rate')
    rk          ${r^{k}}$       (long_name='rental rate of capital')
    k           ${k^{s}}$       (long_name='Capital services')
    pk          ${q}$           (long_name='real value of existing capital stock')
    c           ${c}$           (long_name='Consumption')
    inve        ${i}$           (long_name='Investment')
    y           ${y}$           (long_name='Output')
    lab         ${l}$           (long_name='hours worked')
    pinf        ${\pi}$         (long_name='Inflation')
    w           ${w}$           (long_name='real wage')
    r           ${r}$           (long_name='nominal interest rate')
    a           ${\varepsilon_a}$       (long_name='productivity process')
    b           ${c_2*\varepsilon_t^b}$ (long_name='Scaled risk premium shock')
    g           ${\varepsilon^g}$       (long_name='Exogenous spending')
    qs          ${\varepsilon^i}$       (long_name='Investment-specific technology')
    ms          ${\varepsilon^r}$       (long_name='Monetary policy shock process')
    spinf       ${\varepsilon^p}$       (long_name='Price markup shock process')
    sw          ${\varepsilon^w}$       (long_name='Wage markup shock process')
    kpf         ${k^{flex}}$            (long_name='Capital stock flex price economy')
    kp          ${k}$           (long_name='Capital stock')
    ;

varexo ea       ${\eta^a}$      (long_name='productivity shock')
    eb          ${\eta^b}$      (long_name='risk premium shock')
    eg          ${\eta^g}$      (long_name='Spending shock')
    eqs         ${\eta^i}$      (long_name='Investment-specific technology shock')
    em          ${\eta^m}$      (long_name='Monetary policy shock')
    epinf       ${\eta^{p}}$    (long_name='Price markup shock')
    ew          ${\eta^{w}}$    (long_name='Wage markup shock')
    ;

parameters curvw ${\varepsilon_w}$  (long_name='Curvature Kimball aggregator wages')
    cgy         ${\rho_{ga}}$       (long_name='Feedback technology on exogenous spending')
    curvp       ${\varepsilon_p}$   (long_name='Curvature Kimball aggregator prices')
    constelab   ${\bar l}$          (long_name='steady state hours')
    constepinf  ${\bar \pi}$        (long_name='steady state inflation rate')
    constebeta  ${100(\beta^{-1}-1)}$ (long_name='time preference rate in percent')
    cmaw        ${\mu_w}$           (long_name='coefficient on MA term wage markup')
    cmap        ${\mu_p}$           (long_name='coefficient on MA term price markup')
    calfa       ${\alpha}$          (long_name='capital share')
    czcap       ${\psi}$            (long_name='capacity utilization cost')
    csadjcost   ${\varphi}$         (long_name='investment adjustment cost')
    ctou        ${\delta}$          (long_name='depreciation rate')
    csigma      ${\sigma_c}$        (long_name='risk aversion')
    chabb       ${\lambda}$         (long_name='external habit degree')
    ccs         ${d_4}$             (long_name='Unused parameter')
    cinvs       ${d_3}$             (long_name='Unused parameter')
    cfc         ${\phi_p}$          (long_name='fixed cost share')
    cindw       ${\iota_w}$         (long_name='Indexation to past wages')
    cprobw      ${\xi_w}$           (long_name='Calvo parameter wages')
    cindp       ${\iota_p}$         (long_name='Indexation to past prices')
    cprobp      ${\xi_p}$           (long_name='Calvo parameter prices')
    csigl       ${\sigma_l}$        (long_name='Frisch elasticity')
    clandaw     ${\phi_w}$          (long_name='Gross markup wages')
    crdpi       ${r_{\Delta \pi}}$  (long_name='Unused parameter')
    crpi        ${r_{\pi}}$         (long_name='Taylor rule inflation feedback')
    crdy        ${r_{\Delta y}}$    (long_name='Taylor rule output growth feedback')
    cry         ${r_{y}}$           (long_name='Taylor rule output level feedback')
    crr         ${\rho}$            (long_name='interest rate persistence')
    crhoa       ${\rho_a}$          (long_name='persistence productivity shock')
    crhoas      ${d_2}$             (long_name='Unused parameter')
    crhob       ${\rho_b}$          (long_name='persistence risk premium shock')
    crhog       ${\rho_g}$          (long_name='persistence spending shock')
    crhols      ${d_1}$             (long_name='Unused parameter')
    crhoqs      ${\rho_i}$          (long_name='persistence risk premium shock')
    crhoms      ${\rho_r}$          (long_name='persistence monetary policy shock')
    crhopinf    ${\rho_p}$          (long_name='persistence price markup shock')
    crhow       ${\rho_w}$          (long_name='persistence wage markup shock')
    ctrend      ${\bar \gamma}$     (long_name='net growth rate in percent')
    cg          ${\frac{\bar g}{\bar y}}$ (long_name='steady state exogenous spending share')
    ;

ctou=.025;
clandaw=1.5;
cg=0.18;
curvp=10;
curvw=10;

calfa=.24;
cbeta=.9995;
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

model(linear);
#cpie=1+constepinf/100;
#cgamma=1+ctrend/100;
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

      0*(1-calfa)*a + 1*a =  calfa*rkf+(1-calfa)*(wf)  ;
      zcapf =  (1/(czcap/(1-czcap)))* rkf  ;
      rkf =  (wf)+labf-kf ;
      kf =  kpf(-1)+zcapf ;
      invef = (1/(1+cbetabar*cgamma))* (  invef(-1) + cbetabar*cgamma*invef(1)+(1/(cgamma^2*csadjcost))*pkf ) +qs ;
      pkf = -rrf-0*b+(1/((1-chabb/cgamma)/(csigma*(1+chabb/cgamma))))*b +(crk/(crk+(1-ctou)))*rkf(1) +  ((1-ctou)/(crk+(1-ctou)))*pkf(1) ;
      cf = (chabb/cgamma)/(1+chabb/cgamma)*cf(-1) + (1/(1+chabb/cgamma))*cf(+1) +((csigma-1)*cwhlc/(csigma*(1+chabb/cgamma)))*(labf-labf(+1)) - (1-chabb/cgamma)/(csigma*(1+chabb/cgamma))*(rrf+0*b) + b ;
      yf = ccy*cf+ciy*invef+g  +  crkky*zcapf ;
      yf = cfc*( calfa*kf+(1-calfa)*labf +a );
      wf = csigl*labf 	+(1/(1-chabb/cgamma))*cf - (chabb/cgamma)/(1-chabb/cgamma)*cf(-1) ;
      kpf =  (1-cikbar)*kpf(-1)+(cikbar)*invef + (cikbar)*(cgamma^2*csadjcost)*qs ;
      mc =  calfa*rk+(1-calfa)*(w) - 1*a - 0*(1-calfa)*a ;
      zcap =  (1/(czcap/(1-czcap)))* rk ;
      rk =  w+lab-k ;
      k =  kp(-1)+zcap ;
      inve = (1/(1+cbetabar*cgamma))* (inve(-1) + cbetabar*cgamma*inve(1)+(1/(cgamma^2*csadjcost))*pk ) +qs ;
      pk = -r+pinf(1)-0*b
            + (1/((1-chabb/cgamma)/(csigma*(1+chabb/cgamma))))*b
            + (crk/(crk+(1-ctou)))*rk(1)
            + ((1-ctou)/(crk+(1-ctou)))*pk(1) ;
      c = (chabb/cgamma)/(1+chabb/cgamma)*c(-1)
            + (1/(1+chabb/cgamma))*c(+1)
            +((csigma-1)*cwhlc/(csigma*(1+chabb/cgamma)))*(lab-lab(+1))
            - (1-chabb/cgamma)/(csigma*(1+chabb/cgamma))*(r-pinf(+1) + 0*b) +b ;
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

dy=y-y(-1)+ctrend;
dc=c-c(-1)+ctrend;
dinve=inve-inve(-1)+ctrend;
dw=w-w(-1)+ctrend;
pinfobs = 1*(pinf) + constepinf;
robs    = 1*(r) + conster;
labobs  = lab + constelab;

end;

steady_state_model;
dy=ctrend;
dc=ctrend;
dinve=ctrend;
dw=ctrend;
pinfobs = constepinf;
robs = (((1+constepinf/100)/((1/(1+constebeta/100))*(1+ctrend/100)^(-csigma)))-1)*100;
labobs = constelab;
end;

varobs dy dc dinve labobs pinfobs dw robs;

shocks;
var ea;   stderr 0.4618;
var eb;   stderr 1.8513;
var eg;   stderr 0.6090;
var eqs;  stderr 0.6017;
var em;   stderr 0.2397;
var epinf; stderr 0.1455;
var ew;   stderr 0.2089;
end;

estimated_params;
stderr ea,0.4618,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr eb,0.1818513,0.025,5,INV_GAMMA_PDF,0.1,2;
stderr eg,0.6090,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr eqs,0.46017,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr em,0.2397,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr epinf,0.1455,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr ew,0.2089,0.01,3,INV_GAMMA_PDF,0.1,2;
crhoa,.9676 ,.01,.9999,BETA_PDF,0.5,0.20;
crhob,.2703,.01,.9999,BETA_PDF,0.5,0.20;
crhog,.9930,.01,.9999,BETA_PDF,0.5,0.20;
crhoqs,.5724,.01,.9999,BETA_PDF,0.5,0.20;
crhoms,.3,.01,.9999,BETA_PDF,0.5,0.20;
crhopinf,.8692,.01,.9999,BETA_PDF,0.5,0.20;
crhow,.9546,.001,.9999,BETA_PDF,0.5,0.20;
cmap,.7652,0.01,.9999,BETA_PDF,0.5,0.2;
cmaw,.8936,0.01,.9999,BETA_PDF,0.5,0.2;
csadjcost,6.3325,2,15,NORMAL_PDF,4,1.5;
csigma,1.2312,0.25,3,NORMAL_PDF,1.50,0.375;
chabb,0.7205,0.001,0.99,BETA_PDF,0.7,0.1;
cprobw,0.7937,0.3,0.95,BETA_PDF,0.5,0.1;
csigl,2.8401,0.25,10,NORMAL_PDF,2,0.75;
cprobp,0.7813,0.5,0.95,BETA_PDF,0.5,0.10;
cindw,0.4425,0.01,0.99,BETA_PDF,0.5,0.15;
cindp,0.3291,0.01,0.99,BETA_PDF,0.5,0.15;
czcap,0.2648,0.01,1,BETA_PDF,0.5,0.15;
cfc,1.4672,1.0,3,NORMAL_PDF,1.25,0.125;
crpi,1.7985,1.0,3,NORMAL_PDF,1.5,0.25;
crr,0.8258,0.5,0.975,BETA_PDF,0.75,0.10;
cry,0.0893,0.001,0.5,NORMAL_PDF,0.125,0.05;
crdy,0.2239,0.001,0.5,NORMAL_PDF,0.125,0.05;
constepinf,0.7,0.1,2.0,GAMMA_PDF,0.625,0.1;
constebeta,0.7420,0.01,2.0,GAMMA_PDF,0.25,0.1;
constelab,1.2918,-10.0,10.0,NORMAL_PDF,0.0,2.0;
ctrend,0.3982,0.1,0.8,NORMAL_PDF,0.4,0.10;
cgy,0.05,0.01,2.0,NORMAL_PDF,0.5,0.25;
calfa,0.24,0.01,1.0,NORMAL_PDF,0.3,0.05;
end;

// IRF-MATCHING NSP ESTIMATION
// System prior: DSGE IRFs ~ N(VAR IRFs, sigma_VAR)
// W(theta) = 1 since IRFs are deterministic in theta (no epsilon dependence)
// This is NSP = Andrle & Plasil (2018) in this special case
// prior_trunc=0 variant of Smets_Wouters_2007_45_irf_s66.mod (2026-10-16, user decision: all columns prior_trunc=0,
// as Publ/Updated/Shadow). Model, priors, data, sample and IRF restriction unchanged; only prior_trunc and the optimiser.
// -DMC=6 -DCOLD : original cold recipe (default mode-6, MaxIter 200, start = estimated_params init values)
// -DMC=6        : short mode-6 (NumberOfMh 2, nclimb-mh 20000, InitialCovarianceMatrix prior) from -DMF
// -DMC=4        : csminwel polish from -DMF
estimation(
@#if MC == 4
    optim=('MaxIter',200),
@#else
@#ifdef COLD
    optim=('MaxIter',200),
@#else
    optim=('NumberOfMh',2,'ncov-mh',20000,'nscale-mh',200000,'nclimb-mh',20000,'InitialCovarianceMatrix','prior'),
@#endif
@#endif
@#ifdef MF
    mode_file='@{MF}',
@#endif
    datafile=usmodel_data_extended_covidmissing,
    mode_compute=@{MC},
    first_obs=75,
    presample=4,
    lik_init=2,
    prefilter=0,
    prior_trunc=0,
    mh_replic=0,
    mh_nblocks=2,
    mh_jscale=0.20,
    mh_drop=0.2,
    nograph,
    nodiagnostic
);

stoch_simul(irf=20, irf_shocks=(em)) dy pinfobs robs;
