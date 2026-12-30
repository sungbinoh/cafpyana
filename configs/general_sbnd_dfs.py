from makedf.makedf import *

DFS = [
    make_hdrdf,
    make_potdf_bnb,
    make_mcnudf,            # one row per true neutrino interaction
    make_geniesystdf,       # genie weights, one row per true neutrino (same index as nu_df)
    make_fluxsystdf,        # flux weights, one row per true neutrino
    make_g4systdf,          # geant4 reinteraction weights, one row per true neutrino
    make_mcprimdf,          # one row per primary particle of each true neutrino
    make_trueparticledf,    # one row per true (G4) particle from neutrino interactions
    make_slcdf_barycenterFM, # one row per slice, with the barycenter flash matching
    make_pfpdf,             # one row per pfp
    make_pfpcalodf_plane0,  # one row per hit, only for pfps with trackScore > 0.4
    make_pfpcalodf_plane1,
    make_pfpcalodf_plane2,
]
NAMES = [
    "hdr_df",
    "pot_df",
    "nu_df",
    "genie_syst_df",
    "flux_syst_df",
    "g4_syst_df",
    "nuprim_df",
    "trueparticles_df",
    "pandora_slc_df",
    "pandora_pfp_df",
    "pandora_pfp_calo_plane0_df",
    "pandora_pfp_calo_plane1_df",
    "pandora_pfp_calo_plane2_df",
]
