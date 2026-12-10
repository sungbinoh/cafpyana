from . import calo
import pandas as pd
import numpy as np
import sqlite3
import uproot

larsoft_data_v = "v1_02_02"
icarus_data_v = "v10_06_06"
sbnd_data_v = "v01_35_00"

rr_max_cut_chi2 = 25. ## for resolving MC's hit RR cut, after fixing the issue, put this value to 26.

#### == use pandora_df_calo_update to apply these changes
ICARUS_CALO_PARAMS = {
    "alpha_emb": 0.904,
    "beta_90": 0.204,
    "R_emb": 1.25,
    "gains": [0.016751, 0.012755, 0.012516],
    "c_cal_frac": [1., 1., 1.],
}

#### Default
#### == For each element, the first entry is for MC and the second entry is for the data
SBND_CALO_PARAMS = {
    "alpha_emb": [0.904, 0.904],
    "beta_90": [0.204, 0.204],
    "R_emb": [1.25, 1.25],
    "gains": [
        [0.0203521, 0.0202351, 0.0200727], ## MC
        [0.0223037, 0.0219534, 0.0215156]], ## Data
    "c_cal_frac": [1., 1., 1.],
    "etau": [100., 35.], ## first value for MC and second value for data
}


# calo variations
# variations on recombination parameters are taken from the ICARUS measurement uncertainties
SBND_CALO_VARIATIONS = {
    "cv": SBND_CALO_PARAMS,
    "ccal_p": {**SBND_CALO_PARAMS, "c_cal_frac": [1.02, 1.02, 1.02]},
    "ccal_m": {**SBND_CALO_PARAMS, "c_cal_frac": [0.98, 0.98, 0.98]},
    "alpha_p": {**SBND_CALO_PARAMS, "alpha_emb": [0.904+0.008, 0.904+0.008]},
    "alpha_m": {**SBND_CALO_PARAMS, "alpha_emb": [0.904-0.008, 0.904-0.008]},
    "beta_p": {**SBND_CALO_PARAMS, "beta_90": [0.204+0.008, 0.204+0.008]},
    "beta_m": {**SBND_CALO_PARAMS, "beta_90": [0.204-0.008, 0.204-0.008]},
    "R_p": {**SBND_CALO_PARAMS, "R_emb": [1.25+0.02, 1.25+0.02]},
    "R_m": {**SBND_CALO_PARAMS, "R_emb": [1.25-0.02, 1.25-0.02]},
    "R_p25": {**SBND_CALO_PARAMS, "R_emb": [1.25+0.25, 1.25+0.25]},  # SBND-only large R+0.25 test
}

ICARUS_CALO_VARIATIONS = {
    "cv": ICARUS_CALO_PARAMS,
    "ccal_p": {**ICARUS_CALO_PARAMS, "c_cal_frac": [1.01, 1.01, 1.01]},
    "ccal_m": {**ICARUS_CALO_PARAMS, "c_cal_frac": [0.98, 0.98, 0.98]},
    "alpha_p": {**ICARUS_CALO_PARAMS, "alpha_emb": 0.904+0.008},
    "alpha_m": {**ICARUS_CALO_PARAMS, "alpha_emb": 0.904-0.008},
    "beta_p": {**ICARUS_CALO_PARAMS, "beta_90": 0.204+0.008},
    "beta_m": {**ICARUS_CALO_PARAMS, "beta_90": 0.204-0.008},
    "R_p": {**ICARUS_CALO_PARAMS, "R_emb": 1.25+0.02},
    "R_m": {**ICARUS_CALO_PARAMS, "R_emb": 1.25-0.02},
}

# SPINE charge-scale + smearing variation ("spineQ"), from spine-prod:
#   SBND:   config/infer/sbnd/modifier/smearing/mod_smearing_260818.yaml
#   ICARUS: config/infer/icarus/modifier/charge_scale/mod_charge_scale_260813.yaml
# x is the per-hit post-calibration, pre-gain charge [ADC] (not dQ/dx). The
# response function is applied first, then the multiplicative normal smearing.
SPINEQ_CHARGE_VARIATIONS = {
    "SBND": {
        "response": lambda x: 0.9894425*x + 7.6032e-7*x*x - 2.552e-7*x*x*x + 6.74704e-11*x*x*x*x,
        "smear": 0.15,
    },
    "ICARUS": {
        "response": lambda x: 1.0279*x - 0.000287*x*x + 2.4915e-7*x*x*x - 4.522989e-11*x*x*x*x,
        "smear": 0.14953,
    },
}

# "spinedQ": the same response + smearing, but applied to the hit charge
# "voxelized" to a 0.3 cm length, x = Q / (pitch / 0.3) = dQ/dx * 0.3 [ADC],
# i.e. the charge the hit would deposit in a 3 mm SPINE voxel.
SPINEDQ_VOXEL_LENGTH = 0.3 # cm
SPINEDQ_CHARGE_VARIATIONS = {det: {**v, "length": SPINEDQ_VOXEL_LENGTH} for det, v in SPINEQ_CHARGE_VARIATIONS.items()}


# dE/dx bias variation (ICARUS-only): scale the corrected dE/dx up by a
# spline of dE/dx, taken from a TSpline3 stored under key "Spline3".
# Domain x = dE/dx [MeV/cm] in [0, 40]; value y = multiplicative scale.
DEDX_BIAS_SPLINE_F = "/pnfs/sbn/persistent/users/gputnam/gen1-osc-files/spline_dedx_variation.root"
_dedx_bias_knots = None

def _load_dedx_bias_spline():
    # load the TSpline3 knots (fX, fY, fB, fC, fD) once, lazily, so SBND-only
    # or no-calo-syst runs never touch the pnfs file
    global _dedx_bias_knots
    if _dedx_bias_knots is None:
        # read via xrootd so grid worker nodes (no /pnfs POSIX mount) can open it
        # (same /pnfs -> xrootd rewrite as pyanalib/ntuple_glob.py)
        _spline_f = DEDX_BIAS_SPLINE_F.replace("/pnfs", "root://fndcadoor.fnal.gov:1094/pnfs/fnal.gov/usr")
        poly = uproot.open(_spline_f)["Spline3"].member("fPoly")
        X = np.array([p.member("fX") for p in poly])
        Y = np.array([p.member("fY") for p in poly])
        B = np.array([p.member("fB") for p in poly])
        C = np.array([p.member("fC") for p in poly])
        D = np.array([p.member("fD") for p in poly])
        _dedx_bias_knots = (X, Y, B, C, D)
    return _dedx_bias_knots

def dedx_bias_scale(dedx):
    # evaluate the TSpline3 exactly as a piecewise cubic, clipping to its domain
    X, Y, B, C, D = _load_dedx_bias_spline()
    x = np.clip(np.asarray(dedx, dtype=float), X[0], X[-1])
    i = np.clip(np.searchsorted(X, x) - 1, 0, len(X) - 2)
    dx = x - X[i]
    return Y[i] + dx*(B[i] + dx*(C[i] + dx*D[i]))

# SBND Y-Z charge-scale variation ("spineYZQ"): a per-hit multiplicative scale
# on the calibrated, pre-gain charge, applied on top of the YZ calibration.
# Same layout as the SBND YZ calibration maps: TH2D "CzyHist_<plane>_<tpc>",
# axis 0 = z, axis 1 = y. Only the collection plane (2) is provided; hits on
# other planes or outside the map are left unscaled.
SBND_YZ_VARIATION_F = "/pnfs/sbn/persistent/users/gputnam/gen1-osc-files/sbnd_MattMod_YZ.root"
_sbnd_yz_var = None

def _load_sbnd_yz_variation():
    # load the maps once, lazily, so ICARUS-only or no-calo-syst runs never
    # touch the pnfs file; read via xrootd so grid worker nodes can open it
    global _sbnd_yz_var
    if _sbnd_yz_var is None:
        _f = uproot.open(SBND_YZ_VARIATION_F.replace("/pnfs", "root://fndcadoor.fnal.gov:1094/pnfs/fnal.gov/usr"))
        _sbnd_yz_var = {}
        for k in _f.keys(cycle=False):
            if not k.startswith("CzyHist_"):
                continue
            plane, tpc = map(int, k.split("_")[1:3])
            h = _f[k]
            _sbnd_yz_var[(tpc, plane)] = (h.axis(0).edges(), h.axis(1).edges(), h.values())
    return _sbnd_yz_var

def sbnd_yz_variation_scale(dqdxdf):
    maps = _load_sbnd_yz_variation()
    scale = np.ones(len(dqdxdf))
    tpc = dqdxdf.tpc.values
    plane = dqdxdf.plane.values
    for (itpc, iplane), (zedges, yedges, vals) in maps.items():
        sel = (tpc == itpc) & (plane == iplane)
        zbin = np.searchsorted(zedges, dqdxdf.z.values[sel]) - 1
        ybin = np.searchsorted(yedges, dqdxdf.y.values[sel]) - 1
        inmap = (zbin >= 0) & (zbin < vals.shape[0]) & (ybin >= 0) & (ybin < vals.shape[1])
        s = np.ones(sel.sum())
        s[inmap] = vals[zbin[inmap], ybin[inmap]]
        s[~(s > 0)] = 1. # empty bins (and NaN) -> no scaling
        scale[sel] = s
    return pd.Series(scale, index=dqdxdf.index)

SPINEYZQ_CHARGE_VARIATIONS = {
    "SBND": {"yz_scale": sbnd_yz_variation_scale},
}

def chi2(hitdf, exprr, expdedx, experr, dedxname="dedx", rr_min=None):
    dedx_exp = pd.cut(hitdf.rr, exprr, labels=expdedx).astype(float)
    dedx_err = pd.cut(hitdf.rr, exprr, labels=experr).astype(float)

    dedx_res = (0.04231 + 0.0001783*hitdf[dedxname]**2)*hitdf[dedxname]

    v_chi2 = (hitdf[dedxname] - dedx_exp)**2 / (dedx_err**2 + dedx_res**2)

    when_chi2 = (hitdf.rr < rr_max_cut_chi2) & ~hitdf.firsthit & ~hitdf.lasthit & (hitdf[dedxname] < 1000.)

    # optionally drop hits nearest the track end (small residual range)
    if rr_min is not None:
        when_chi2 = when_chi2 & (hitdf.rr >= rr_min)

    chi2_group = v_chi2[when_chi2].groupby(level=list(range(hitdf.index.nlevels-1)))

    return chi2_group.sum() / chi2_group.size(), chi2_group.size()

def chi2u(hitdf, dedxname="dedx", rr_min=None):
    return chi2(hitdf, muon_rr, muon_dedx, muon_yerr, dedxname, rr_min=rr_min)

def chi2p(hitdf, dedxname="dedx", rr_min=None):
    return chi2(hitdf, proton_rr, proton_dedx, proton_yerr, dedxname, rr_min=rr_min)

def chi2par(hitdf, dedxname="dedx", par=""):
    if par == "muon":
        return chi2u(hitdf, dedxname)
    elif par == "proton":
        return chi2p(hitdf, dedxname)
    else:
        raise ValueError(f"Invalid par={par!r}. Expected 'muon' or 'proton'.")

def chi2_ndof(hitdf):
    when_chi2 = (hitdf.rr < rr_max_cut_chi2) & ~hitdf.firsthit & ~hitdf.lasthit & (hitdf.dedx < 1000.)
    chi2_group = v_chi2[when_chi2].groupby(level=list(range(hitdf.index.nlevels-1)))

    return chi2_group.size()

def dqdx(dqdxdf, gain=None, calibrate=None, isMC=False, charge_var=None):
    if calibrate == "ICARUS": 
        # get raw dqdx
        dqdx = dqdxdf.integral / dqdxdf.pitch

        # compute y-scale
        ybin = _yz_ybin(dqdxdf.y, yz_ybin)
        zbin = _yz_zbin(dqdxdf.z, yz_zbin)
        iov = _yz_iov(dqdxdf.run)
        itpc = dqdxdf.tpc // 2 + dqdxdf.cryo*2
        plane = dqdxdf.plane

        yzdf = pd.DataFrame({"ybin": ybin, "zbin": zbin, "itpc": itpc, "plane": plane, "iov": iov})
        yz_scale = yzdf.merge(IC_yz_cal_df, on=["iov", "itpc", "plane", "ybin", "zbin"], how="left", validate="many_to_one").scale
        yz_scale[yz_scale == -999.000000] = 1.
        yz_scale = np.clip(yz_scale, 0.7, 1.3).fillna(1)
        yz_scale.index = dqdxdf.index

        # compute lifetime correction
        iov = _etau_iov(dqdxdf.run)
        etaudf = pd.DataFrame({"itpc": itpc, "iov": iov})
        etau = etaudf.merge(IC_etau_cal_df, on=["iov", "itpc"], how="left", validate="many_to_one").etau
        etau = etau.fillna(np.inf)
        etau.index = dqdxdf.index
        etau[dqdxdf.run == 1] = 3.5e3 # set MC lifetime to MC default

        # compute TPC scale
        iov = _tpc_iov(dqdxdf.run)
        tpcdf = pd.DataFrame({"itpc": itpc, "plane": plane, "iov": iov})
        tpc_scale = tpcdf.merge(IC_tpc_cal_df, on=["iov", "itpc", "plane"], how="left", validate="many_to_one").scale
        tpc_scale.index = dqdxdf.index

        # apply the corrections
        t0 = 0 # assume in time
        tick_period = 0.4 # us
        tanode = 850 # ticks
        tdrift = dqdxdf.t*tick_period - t0 - tanode*tick_period

        dqdx = dqdx * tpc_scale * np.exp(tdrift / etau) / yz_scale
    elif calibrate == "SBND": # TODO: add calibrations?
        # get raw dqdx
        dqdx  = dqdxdf.integral / dqdxdf.pitch

        this_yz_cal_df = SBND_yz_cal_mc_df   if isMC else SBND_yz_cal_data_df
        this_yz_zbin = yz_zbin_sbnd_mc if isMC else yz_zbin_sbnd_data
        this_yz_ybin = yz_ybin_sbnd_mc if isMC else yz_ybin_sbnd_data
        this_etau_df   = SBND_etau_cal_mc_df if isMC else SBND_etau_cal_data_df

        # compute y-scale
        ybin = _yz_ybin(dqdxdf.y, this_yz_ybin)
        zbin = _yz_zbin(dqdxdf.z, this_yz_zbin)
        bin_test_df = pd.DataFrame({"y":dqdxdf.y, "z": dqdxdf.z, "ybin": ybin, "zbin": zbin, "dqdx": dqdx})
        dqdxdf['iov'] = 0 ## FIXME: once SBND has time dep. calo, it should be updated
        iov = dqdxdf.iov ## FIXME: once SBND has time dep. calo, it should be updated
        itpc = dqdxdf.tpc
        plane = dqdxdf.plane

        yzdf = pd.DataFrame({"ybin": ybin, "zbin": zbin, "itpc": itpc, "plane": plane, "iov": iov})
        yz_scale = yzdf.merge(this_yz_cal_df, on=["iov", "itpc", "plane", "ybin", "zbin"], how="left", validate="many_to_one").scale
        yz_scale[yz_scale < 1e-6] = 1.
        yz_scale = yz_scale.fillna(1)
        yz_scale.index = dqdxdf.index

        #yzdf['rr'] = dqdxdf.rr
        #yzdf['scale'] = yz_scale
        #print(yzdf[yzdf.rr < 26.].head(50))
        # compute lifetime correction
        iov = dqdxdf.iov ## FIXME: once SBND has time dep. calo, it should be updated
        etaudf = pd.DataFrame({"itpc": itpc, "iov": iov})
        etau = etaudf.merge(this_etau_df, on=["iov", "itpc"], how="left", validate="many_to_one").etau
        etau = etau.fillna(np.inf)
        etau.index = dqdxdf.index

        # apply the corrections
        t0 = 0 # assume in time
        tdrift = dqdxdf.t / 2000. - 0.2
        dqdx = dqdx * np.exp(tdrift / etau) * yz_scale
        #dqdx = dqdx / yz_scale

    else: # if not specified, rely on input calibration
        dqdx = dqdxdf.dqdx

    # charge variation (e.g. SPINEQ_CHARGE_VARIATIONS): act on the calibrated,
    # pre-gain charge [ADC] -- Y-Z scale, response function, then smearing
    # (each optional). The charge is taken over the hit pitch, or over a fixed
    # "length" if given.
    if charge_var is not None:
        length = charge_var.get("length", dqdxdf.pitch)
        q = dqdx * length
        if "yz_scale" in charge_var:
            q = q * charge_var["yz_scale"](dqdxdf)
        if "response" in charge_var:
            q = charge_var["response"](q)
        if "smear" in charge_var:
            q = q * np.random.normal(loc=1., scale=charge_var["smear"], size=q.size)
        dqdx = q / length

    # apply gain
    if gain == "ICARUS":
        gains = ICARUS_CALO_PARAMS["gains"]
        gain_perhit = pd.Series(1.0, dqdxdf.index)
        for iplane, g in enumerate(gains):
            gain_perhit[dqdxdf.plane == iplane] = 1.0/g
    elif gain == "SBND": # TODO
        gains = SBND_CALO_PARAMS["gains"][0] if isMC else SBND_CALO_PARAMS["gains"][1]
        gain_perhit = pd.Series(1.0, dqdxdf.index)
        for iplane, g in enumerate(gains):
            gain_perhit[dqdxdf.plane == iplane] = 1.0/g
    else:
        gain_perhit = 1

    return dqdx*gain_perhit

def dedx(dqdxdf, gain=None, calibrate=None, plane=2, isMC=False, smear=-1, sqrt_smear=-1, scale=1, new_calo_params=None, dedx_bias=False, charge_var=None):
    dqdx_v = dqdx(dqdxdf, gain=gain, calibrate=calibrate, isMC=isMC, charge_var=charge_var)
    if gain == "SBND":

        if new_calo_params is None:
            calo_params = SBND_CALO_PARAMS
        else:
            calo_params = new_calo_params

        scalegain = calo_params['c_cal_frac'][plane]
        this_alpha_emb = calo_params["alpha_emb"][0] if isMC else calo_params["alpha_emb"][1]
        this_beta_90 = calo_params["beta_90"][0] if isMC else calo_params["beta_90"][1]
        this_R_emb = calo_params["R_emb"][0] if isMC else calo_params["R_emb"][1]
        dedx = calo.recombination_cor(scale*dqdx_v/scalegain, dqdxdf.phi, dqdxdf.efield, dqdxdf.rho, this_alpha_emb, this_beta_90, this_R_emb)

    elif gain == "ICARUS":
        if new_calo_params is None:
            calo_params = ICARUS_CALO_PARAMS
        else:
            calo_params = new_calo_params

        scalegain = calo_params['c_cal_frac'][plane]
        this_alpha_emb = calo_params["alpha_emb"]
        this_beta_90 = calo_params["beta_90"]
        this_R_emb = calo_params["R_emb"]

        dedx = calo.recombination_cor(scale*dqdx_v/scalegain, dqdxdf.phi, dqdxdf.efield, dqdxdf.rho, this_alpha_emb, this_beta_90, this_R_emb)

    else:
        scalegain = 1.
        dedx = calo.recombination_cor(scale*dqdx_v/scalegain, dqdxdf.phi, dqdxdf.efield, dqdxdf.rho)

    # dE/dx bias variation: scale the corrected dE/dx up by the spline of dE/dx
    if dedx_bias:
        dedx = dedx * dedx_bias_scale(dedx)

    if smear > 0:
        dedx = dedx*np.clip(np.random.normal(loc=1., scale=smear, size=dedx.size), 0, 2)
    elif sqrt_smear > 0:
        dedx = dedx*np.clip(np.random.normal(loc=1., scale=sqrt_smear/np.sqrt(dedx/5.), size=dedx.size), 0, 2)

    return dedx

def _yz_ybin(y, yz_ybin):
    return np.searchsorted(yz_ybin, y) - 1

def _yz_zbin(z, yz_zbin):
    return np.searchsorted(yz_zbin, z) - 1

def _yz_iov(run): 
    iov = __iov(run, IC_yz_cal_iovdf)
    iov[run == 1] = 5 # non-Overlay MC default to Run 4
    return iov

def _etau_iov(run):
    iov = __iov(run, IC_etau_cal_iovdf)
    iov[run == 1] = -1 # non-Overlay MC default to no run
    return iov

def _tpc_iov(run):
    iov = __iov(run, IC_tpc_cal_iovdf)
    iov[run == 1] = 4 # non-Overlay MC default to Run 4
    return iov
    

def __iov(run, df):
    return pd.cut(run, list(df.run) + [np.inf], labels=df.iov).astype(float).fillna(-1).astype(int)

##############################
# EXPECTED dE/dx FILES
##############################
datadir = "/cvmfs/larsoft.opensciencegrid.org/products/larsoft_data/" + larsoft_data_v + "/ParticleIdentification/"
fhist = datadir + "dEdxrestemplates.root"

profp = uproot.open(fhist)["dedx_range_pro"]
profmu = uproot.open(fhist)["dedx_range_mu"]

proton_dedx = profp.values()
proton_rr = profp.axis().edges()
proton_yerr = profp.errors(error_mode="s")
for i in range(len(proton_yerr)):
    if proton_yerr[i] < 1e-6:
        proton_yerr[i] = (proton_yerr[i-1] + proton_yerr[i+1]) / 2
    if proton_dedx[i] < 1e-6:
        proton_dedx[i] = (proton_dedx[i-1] + proton_dedx[i+1]) / 2

muon_dedx = profmu.values()
muon_rr = profmu.axis().edges()
muon_rr_center = profmu.axis().centers()
muon_yerr = profmu.errors(error_mode="s")

##############################
# ICARUS TPC calo files
##############################
# ICARUS CALIBRATION DATABASES
IC_yz_cal_f = "/cvmfs/icarus.opensciencegrid.org/products/icarus/icarus_data/" + icarus_data_v + "/icarus_data/database/tpc_yz_correction_allplanes_data.db"
IC_yz_cal_db = "tpc_yz_correction_allplanes_data_data"
IC_yz_cal_iov = "tpc_yz_correction_allplanes_data_iovs"

IC_etau_cal_f = "/cvmfs/icarus.opensciencegrid.org/products/icarus/icarus_data/" + icarus_data_v + "/icarus_data/database/tpc_elifetime_data.db"
IC_etau_cal_db = "tpc_elifetime_data_data"
IC_etau_cal_iov = "tpc_elifetime_data_iovs"

IC_tpc_cal_f = "/cvmfs/icarus.opensciencegrid.org/products/icarus/icarus_data/" + icarus_data_v + "/icarus_data/database/tpc_dqdxcalibration_allplanes_data.db"
IC_tpc_cal_db = "tpc_dqdxcalibration_allplanes_data_data"
IC_tpc_cal_iov = "tpc_dqdxcalibration_allplanes_data_iovs"

# LOAD THE YZ CALIBRATION
yz_ybin = np.linspace(-180, 130, 32)
yz_ylos = yz_ybin[:-1]
yz_yhis = yz_ybin[1:]
yz_ys = (yz_ylos + yz_yhis) / 2.

yz_zbin = np.linspace(-900, 900, 181)
yz_zlos = yz_zbin[:-1]
yz_zhis = yz_zbin[1:]
yz_zs = (yz_zlos + yz_zhis) / 2.

conn = sqlite3.connect(IC_yz_cal_f)
cursor = conn.cursor()
cursor.execute("SELECT * FROM %s" % IC_yz_cal_db)
rows = cursor.fetchall()
data = list(zip(*rows))
IC_yz_cal_df = pd.DataFrame({
  "iov": data[0],
  "plane": data[2],
  "tpc": data[3],
  "ybin": data[4],
  "zbin": data[5],
  "scale": data[6]
})
IC_yz_cal_df["itpc"] = 0 
IC_yz_cal_df.loc[IC_yz_cal_df.tpc == "EE", "itpc"] = 0
IC_yz_cal_df.loc[IC_yz_cal_df.tpc == "EW", "itpc"] = 1
IC_yz_cal_df.loc[IC_yz_cal_df.tpc == "WE", "itpc"] = 2
IC_yz_cal_df.loc[IC_yz_cal_df.tpc == "WW", "itpc"] = 3
del IC_yz_cal_df["tpc"]

cursor.execute("SELECT * FROM %s WHERE ACTIVE=1" % IC_yz_cal_iov)
rows = cursor.fetchall()
data = list(zip(*rows))
IC_yz_cal_iovdf = pd.DataFrame({
  "iov": data[0],
  "begin_time": data[1],
})
IC_yz_cal_iovdf["run"] = IC_yz_cal_iovdf.begin_time % 1000000000
IC_yz_cal_iovdf.sort_values(by="run", inplace=True)
conn.close()

# LOAD THE LIFETIME CALIBRATION
conn = sqlite3.connect(IC_etau_cal_f)
cursor = conn.cursor()
cursor.execute("SELECT * FROM %s" % IC_etau_cal_db)
rows = cursor.fetchall()
data = list(zip(*rows))
IC_etau_cal_df = pd.DataFrame({
  "iov": data[0],
  "itpc": data[1],
  "etau": data[2]
})

cursor.execute("SELECT * FROM %s WHERE ACTIVE=1" % IC_etau_cal_iov)
rows = cursor.fetchall()
data = list(zip(*rows))
IC_etau_cal_iovdf = pd.DataFrame({
  "iov": data[0],
  "begin_time": data[1],
})
IC_etau_cal_iovdf["run"] = IC_etau_cal_iovdf.begin_time % 1000000000
IC_etau_cal_iovdf.sort_values(by="run", inplace=True)
conn.close()

# LOAD THE TPC SCALE
conn = sqlite3.connect(IC_tpc_cal_f)
cursor = conn.cursor()
cursor.execute("SELECT * FROM %s" % IC_tpc_cal_db)
rows = cursor.fetchall()
data = list(zip(*rows))
IC_tpc_cal_df = pd.DataFrame({
  "iov": data[0],
  "plane": data[2],
  "tpc": data[3],
  "scale": data[4]
})
IC_tpc_cal_df["itpc"] = 0 
IC_tpc_cal_df.loc[IC_tpc_cal_df.tpc == "EE", "itpc"] = 0
IC_tpc_cal_df.loc[IC_tpc_cal_df.tpc == "EW", "itpc"] = 1
IC_tpc_cal_df.loc[IC_tpc_cal_df.tpc == "WE", "itpc"] = 2
IC_tpc_cal_df.loc[IC_tpc_cal_df.tpc == "WW", "itpc"] = 3
del IC_tpc_cal_df["tpc"]

cursor.execute("SELECT * FROM %s WHERE ACTIVE=1" % IC_tpc_cal_iov)
rows = cursor.fetchall()
data = list(zip(*rows))
IC_tpc_cal_iovdf = pd.DataFrame({
  "iov": data[0],
  "begin_time": data[1],
})
IC_tpc_cal_iovdf["run"] = IC_tpc_cal_iovdf.begin_time % 1000000000
IC_tpc_cal_iovdf.sort_values(by="run", inplace=True)
conn.close()

##############################
# SBND TPC calo files
##############################
SBND_yz_cal_mc_f = "/cvmfs/sbnd.opensciencegrid.org/products/sbnd/sbnd_data/" + sbnd_data_v + "/YZmaps/yz_correction_map_mcp2025b5e18.root"
SBND_yz_cal_data_f = "/cvmfs/sbnd.opensciencegrid.org/products/sbnd/sbnd_data/" + sbnd_data_v + "/YZmaps/yz_correction_map_data1e20.root"

yz_zbin_sbnd_mc = []
yz_ybin_sbnd_mc = []
yz_zbin_sbnd_data = []
yz_ybin_sbnd_data = []

def call_sbnd_yz_corr(map_f):
    maps = []
    z_edges = y_edges = None
    for tpc, plane in [(t, p) for t in range(2) for p in range(3)]:
        this_hist = uproot.open(map_f)["CzyHist_" + str(plane) + "_" + str(tpc)]
        this_yz_zbin = this_hist.axis(0).edges()
        this_yz_ybin = this_hist.axis(1).edges()

        if z_edges is None:
            z_edges, y_edges = this_yz_zbin, this_yz_ybin

        corr = this_hist.values()

        corr_mi = pd.MultiIndex.from_product(
            [range(corr.shape[0]), range(corr.shape[1])],
            names=["zbin", "ybin"]
        )

        corr_df = pd.Series(corr.ravel(), index=corr_mi, name="scale").to_frame()
        corr_df = corr_df.reset_index()

        corr_df['itpc'] = tpc
        corr_df['plane'] = plane
        corr_df['iov'] = 0
        new_order = ["iov", "plane", "ybin", "zbin", "scale", 'itpc']
        corr_df = corr_df[new_order]
        maps.append(corr_df)

    out_df = pd.concat(maps, ignore_index=True)
    return out_df, z_edges, y_edges

SBND_yz_cal_mc_df, yz_zbin_sbnd_mc, yz_ybin_sbnd_mc = call_sbnd_yz_corr(SBND_yz_cal_mc_f)
SBND_yz_cal_data_df, yz_zbin_sbnd_data, yz_ybin_sbnd_data = call_sbnd_yz_corr(SBND_yz_cal_data_f)

SBND_etau_cal_mc_df = pd.DataFrame( {'iov': [0, 0], 'itpc': [0, 1], 'etau': [SBND_CALO_PARAMS["etau"][0], SBND_CALO_PARAMS["etau"][0]]})
SBND_etau_cal_data_df = pd.DataFrame( {'iov': [0, 0], 'itpc': [0, 1], 'etau': [SBND_CALO_PARAMS["etau"][1], SBND_CALO_PARAMS["etau"][1]]})
