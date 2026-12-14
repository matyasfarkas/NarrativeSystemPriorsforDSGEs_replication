/*
 * Galí (2015) baseline New Keynesian model — NO system prior
 * Based on Johannes Pfeifer's Dynare example (Gali_2015.mod)
 * Adapted for Farkas & Jakab (2026), "Narrative System Priors for DSGEs"
 *
 * This is the baseline specification: estimation without any system prior.
 * Data is simulated from the model with 3 active shocks and 3 observables.
 *
 * Original copyright © 2021-2023 Dynare Team (GPL v3+)
 */

var pi          ${\pi}$                 (long_name='inflation')
    y_gap       ${\tilde y}$            (long_name='output gap')
    y_nat       ${y^{nat}}$             (long_name='natural output')
    y           ${y}$                   (long_name='output')
    yhat        ${\hat y}$              (long_name='output deviation from steady state')
    r_nat       ${r^{nat}}$             (long_name='natural interest rate')
    i           ${i}$                   (long_name='nominal interest rate')
    n           ${n}$                   (long_name='hours worked')
    nu          ${\nu}$                 (long_name='AR(1) monetary policy shock process')
    a           ${a}$                   (long_name='AR(1) technology shock process')
    z           ${z}$                   (long_name='AR(1) preference shock process')
    p           ${p}$                   (long_name='price level')
    w           ${w}$                   (long_name='nominal wage')
    c           ${c}$                   (long_name='consumption')
;

varexo  eps_a       ${\varepsilon_a}$   (long_name='technology shock')
        eps_nu      ${\varepsilon_\nu}$ (long_name='monetary policy shock')
        eps_z       ${\varepsilon_z}$   (long_name='preference shock innovation')
       ;

parameters alppha       ${\alpha}$     (long_name='capital share')
    betta               ${\beta}$       (long_name='discount factor')
    rho_a               ${\rho_a}$      (long_name='autocorrelation technology shock')
    rho_nu              ${\rho_{\nu}}$  (long_name='autocorrelation monetary policy shock')
    rho_z               ${\rho_{z}}$    (long_name='autocorrelation preference shock')
    siggma              ${\sigma}$      (long_name='inverse EIS')
    varphi              ${\varphi}$     (long_name='inverse Frisch elasticity')
    phi_pi              ${\phi_{\pi}}$  (long_name='inflation feedback Taylor Rule')
    phi_y               ${\phi_{y}}$    (long_name='output feedback Taylor Rule')
    eta                 ${\eta}$        (long_name='semi-elasticity of money demand')
    epsilon             ${\epsilon}$    (long_name='demand elasticity')
    theta               ${\theta}$      (long_name='Calvo parameter')
    ;

% Calibration (Galí 2015, p. 67 and p. 113-115)
siggma = 1;
varphi = 5;
phi_pi = 1.5;
phi_y  = 0.125;
theta  = 3/4;
rho_nu = 0.5;
rho_z  = 0.5;
rho_a  = 0.9;
betta  = 0.99;
eta    = 3.77;
alppha = 1/4;
epsilon = 9;

model(linear);
#Omega=(1-alppha)/(1-alppha+alppha*epsilon);
#psi_n_ya=(1+varphi)/(siggma*(1-alppha)+varphi+alppha);
#lambda=(1-theta)*(1-betta*theta)/theta*Omega;
#kappa=lambda*(siggma+(varphi+alppha)/(1-alppha));
[name='New Keynesian Phillips Curve eq. (22)']
pi=betta*pi(+1)+kappa*y_gap;
[name='Dynamic IS Curve eq. (23)']
y_gap=-1/siggma*(i-pi(+1)-r_nat)+y_gap(+1);
[name='Interest Rate Rule eq. (26)']
i=phi_pi*pi+phi_y*yhat+nu;
[name='Definition natural rate of interest eq. (24)']
r_nat=-siggma*psi_n_ya*(1-rho_a)*a+(1-rho_z)*z;
[name='Definition natural output, eq. (20)']
y_nat=psi_n_ya*a;
[name='Definition output gap']
y_gap=y-y_nat;
[name='Monetary policy shock']
nu=rho_nu*nu(-1)+eps_nu;
[name='TFP shock']
a=rho_a*a(-1)+eps_a;
[name='Production function (eq. 14)']
y=a+(1-alppha)*n;
[name='Preference shock, p. 54']
z=rho_z*z(-1) - eps_z;
[name='Output deviation from steady state']
yhat=y-steady_state(y);
[name='Definition price level']
pi=p-p(-1);
[name='resource constraint, eq. (12)']
y=c;
[name='FOC labor, eq. (2)']
w-p=siggma*c+varphi*n;
end;

shocks;
    var eps_a  = 0.007^2;   // technology shock std = 0.7%
    var eps_nu = 0.0025^2;  // monetary policy shock std = 25bp
    var eps_z  = 0.005^2;   // preference shock std = 0.5%
end;

% Simulate data with all 3 shocks active
stoch_simul(periods=100,drop=0,irf=0) yhat pi i;
datatomfile('sim_data',{'yhat','pi','i'});

estimated_params;
theta,  0.75, beta_pdf, 0.5, 0.1;
betta,  beta_pdf, 0.993, 0.002;
alppha, beta_pdf, 0.25, 0.02;
end;

varobs yhat pi i;

estimation(datafile='sim_data', mode_compute=5, mh_replic=2001, mh_nblocks=1, diffuse_filter, nobs=100, mh_jscale=0.8);
