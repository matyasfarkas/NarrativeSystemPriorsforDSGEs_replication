# Forward-guidance variant of the linear SW07. Adds to the base model: (1) an
# m1010-style queue of 6 anticipated MP shocks em_l1..em_l6 feeding the Taylor rule
# k quarters ahead via the msl1..msl6 chain, and (2) 6 OIS-style observables
# obs_nominalrate1..6 = E_t[r_{t+k}], written directly as r[k] leads (MacroModelling
# resolves the leads through the policy function). Used by load_sw07_fg_model.
MacroModelling.@model Smets_Wouters_2007_linear_fg begin
    a[0] = calfa * rkf[0] + (1 - calfa) * wf[0]

    zcapf[0] = rkf[0] * 1 / (czcap / (1 - czcap))

    rkf[0] = wf[0] + labf[0] - kf[0]

    kf[0] = zcapf[0] + kpf[-1]

    invef[0] = qs[0] + 1 / (1 + cgamma * cbetabar) * (pkf[0] * 1 / (csadjcost * cgamma ^ 2) + invef[-1] + invef[1] * cgamma * cbetabar)

    pkf[0] = b[0] * (1 / ((1 - chabb / cgamma) / (csigma * (1 + chabb / cgamma)))) - rrf[0] + rkf[1] * (crk / (crk + (1 - ctou))) + pkf[1] * ((1 - ctou) / (crk + (1 - ctou)))

    cf[0] = b[0] + cf[-1] * chabb / cgamma / (1 + chabb / cgamma) + cf[1] * 1 / (1 + chabb / cgamma) + (labf[0] - labf[1]) * ((csigma - 1) * cwhlc / (csigma  *(1 + chabb / cgamma))) - rrf[0] * (1 - chabb / cgamma) / (csigma * (1 + chabb / cgamma))

    yf[0] = g[0] + cf[0] * ccy + invef[0] * ciy + zcapf[0] * crkky

    yf[0] = cfc * (a[0] + calfa * kf[0] + (1 - calfa) * labf[0])

    wf[0] = labf[0] * csigl + cf[0] * 1 / (1 - chabb / cgamma) - cf[-1] * chabb / cgamma / (1 - chabb / cgamma)

    kpf[0] = kpf[-1] * (1 - cikbar) + invef[0] * cikbar + qs[0] * csadjcost * cgamma ^ 2 * cikbar

    mc[0] = calfa * rk[0] + (1 - calfa) * w[0] - a[0]

    zcap[0] = 1 / (czcap / (1 - czcap)) * rk[0]

    rk[0] = w[0] + lab[0] - k[0]

    k[0] = zcap[0] + kp[-1]

    inve[0] = qs[0] + 1 / (1 + cgamma * cbetabar) * (pk[0] * 1 / (csadjcost * cgamma ^ 2) + inve[-1] + inve[1] * cgamma * cbetabar)

    pk[0] = pinf[1] - r[0] + b[0] * 1 / ((1 - chabb / cgamma) / (csigma * (1 + chabb / cgamma))) + rk[1] * (crk / (crk + (1 - ctou))) + pk[1] * ((1 - ctou) / (crk + (1 - ctou)))

    c[0] = b[0] + c[-1] * chabb / cgamma / (1 + chabb / cgamma) + c[1] * 1 / (1 + chabb / cgamma) +
        (lab[0] - lab[1]) * ((csigma - 1) * cwhlc / (csigma * (1 + chabb / cgamma))) - (r[0] - pinf[1]) * (1 - chabb / cgamma) / (csigma * (1 + chabb / cgamma))

    y[0] = g[0] + c[0] * ccy + inve[0] * ciy + zcap[0] * crkky

    y[0] = cfc * (a[0] + calfa * k[0] + (1 - calfa) * lab[0])

    pinf[0] = spinf[0] + 1 / (1 + cindp * cgamma * cbetabar) * (cindp * pinf[-1] + pinf[1] * cgamma * cbetabar + mc[0] * (1 - cprobp) * (1 - cprobp * cgamma * cbetabar) / cprobp / (1 + (cfc - 1) * curvp))

    w[0] = sw[0] + w[-1] * 1 / (1 + cgamma * cbetabar) + w[1] * cgamma * cbetabar / (1 + cgamma * cbetabar) + pinf[-1] * cindw / (1 + cgamma * cbetabar) - pinf[0] * (1 + cindw * cgamma * cbetabar) / (1 + cgamma * cbetabar) + pinf[1] * cgamma * cbetabar / (1 + cgamma * cbetabar) + (csigl * lab[0] + c[0] * 1 / (1 - chabb / cgamma) - c[-1] * chabb / cgamma / (1 - chabb / cgamma) - w[0]) * 1 / (1 + (clandaw - 1) * curvw) * (1 - cprobw) * (1 - cprobw * cgamma * cbetabar) / (cprobw * (1 + cgamma * cbetabar))

    r[0] = pinf[0] * crpi * (1 - crr) + (1 - crr) * cry * (y[0] - yf[0]) + crdy * (y[0] - yf[0] - y[-1] + yf[-1]) + crr * r[-1] + ms[0]

    a[0] = crhoa * a[-1] + z_ea * ea[x]

    b[0] = crhob * b[-1] + z_eb * eb[x]

    g[0] = crhog * g[-1] + z_eg * eg[x] + z_ea * ea[x] * cgy

    qs[0] = crhoqs * qs[-1] + z_eqs * eqs[x]

    # Monetary policy shock process with anticipated component (DSGE.jl m1010 style).
    # ms[0] = current MP shock process; msl1..msl6 = queue of anticipated shocks 1..6 quarters ahead.
    # An anticipated shock em_l_k announced at date t enters msl_k[t]; the queue rotates so
    # msl_k[t+1] = msl_{k+1}[t] (i.e., msl_k[t] = msl_{k+1}[t-1] + z_em_l_k * em_l_k[x]);
    # at the head, msl1[t-1] feeds into ms[t], so em_l_k[t] hits the Taylor rule at t+k.
    ms[0] = crhoms * ms[-1] + z_em * em[x] + msl1[-1]

    msl1[0] = msl2[-1] + z_em_l1 * em_l1[x]
    msl2[0] = msl3[-1] + z_em_l2 * em_l2[x]
    msl3[0] = msl4[-1] + z_em_l3 * em_l3[x]
    msl4[0] = msl5[-1] + z_em_l4 * em_l4[x]
    msl5[0] = msl6[-1] + z_em_l5 * em_l5[x]
    msl6[0] = z_em_l6 * em_l6[x]

    spinf[0] = crhopinf * spinf[-1] + epinfma[0] - cmap * epinfma[-1]

    epinfma[0] = z_epinf * epinf[x]

    sw[0] = crhow * sw[-1] + ewma[0] - cmaw * ewma[-1]

    ewma[0] = z_ew * ew[x]

    kp[0] = kp[-1] * (1 - cikbar) + inve[0] * cikbar + qs[0] * csadjcost * cgamma ^ 2 * cikbar

    dy[0] = ctrend + y[0] - y[-1]

    dc[0] = ctrend + c[0] - c[-1]

    dinve[0] = ctrend + inve[0] - inve[-1]

    pinfobs[0] = constepinf + pinf[0]

    robs[0] = r[0] + conster

    dwobs[0] = ctrend + w[0] - w[-1]

    labobs[0] = lab[0] + constelab

    # OIS-style measurement equations: expected nominal rate i quarters ahead.
    # In DSGE.jl m1010 these are ZZ[i,:] = ZZ[obs_nominalrate,:] * TTT^i, which under
    # rational expectations equals E_t[r_{t+i}]. In MacroModelling syntax, leads in
    # measurement equations are resolved via the policy function.
    obs_nominalrate1[0] = r[1] + conster
    obs_nominalrate2[0] = r[2] + conster
    obs_nominalrate3[0] = r[3] + conster
    obs_nominalrate4[0] = r[4] + conster
    obs_nominalrate5[0] = r[5] + conster
    obs_nominalrate6[0] = r[6] + conster
end

MacroModelling.@parameters Smets_Wouters_2007_linear_fg begin
    ctou = 0.025
    clandaw = 1.5
    cg = 0.18
    curvp = 10
    curvw = 10
    calfa = 0.24
    csigma = 1.5
    cfc = 1.5
    cgy = 0.51
    csadjcost = 6.0144
    chabb = 0.6361
    cprobw = 0.8087
    csigl = 1.9423
    cprobp = 0.6
    cindw = 0.3243
    cindp = 0.47
    czcap = 0.2696
    crpi = 1.488
    crr = 0.8762
    cry = 0.0593
    crdy = 0.2347
    crhoa = 0.9977
    crhob = 0.5799
    crhog = 0.9957
    crhoqs = 0.7165
    crhoms = 0
    crhopinf = 0
    crhow = 0
    cmap = 0
    cmaw = 0
    constelab = 0
    constepinf = 0.7
    constebeta = 0.7420
    ctrend = 0.3982
    z_ea = 0.4618
    z_eb = 1.8513
    z_eg = 0.6090
    z_em = 0.2397
    z_em_l1 = 0.05
    z_em_l2 = 0.05
    z_em_l3 = 0.05
    z_em_l4 = 0.05
    z_em_l5 = 0.05
    z_em_l6 = 0.05
    z_ew = 0.2089
    z_eqs = 0.6017
    z_epinf = 0.1455

    cpie = 1 + constepinf / 100
    cgamma = 1 + ctrend / 100
    cbeta = 1 / (1 + constebeta / 100)
    clandap = cfc
    cbetabar = cbeta * cgamma ^ (-csigma)
    cr = cpie / cbetabar
    crk = 1 / cbetabar - (1 - ctou)
    cw = (calfa ^ calfa * (1 - calfa) ^ (1 - calfa) / (clandap * crk ^ calfa)) ^ (1 / (1 - calfa))
    cikbar = 1 - (1 - ctou) / cgamma
    cik = cikbar * cgamma
    clk = (1 - calfa) / calfa * crk / cw
    cky = cfc * clk ^ (calfa - 1)
    ciy = cik * cky
    ccy = 1 - cg - cik * cky
    crkky = crk * cky
    cwhlc = (1 / clandaw) * (1 - calfa) / calfa * crk * cky / ccy
    conster = (cr - 1) * 100
end
