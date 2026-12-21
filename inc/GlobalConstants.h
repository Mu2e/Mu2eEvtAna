//
// Mu2eEvtAna Constants
// Michael MacKenzie (2025)

#ifndef MU2EEVTANA_GLOBALCONSTANTS_H
#define MU2EEVTANA_GLOBALCONSTANTS_H

// ROOT includes
#include "Rtypes.h"
#include "TString.h"

namespace Mu2eEvtAna {
  enum {
    kMaxTracks = 500, kMaxCaloClusters = 500, kMaxCRVClusters = 100, kMaxSimps = 10000, // split cosmic samples (FamilySplitSource) copy every SimParticle into each event
    kMaxHists = 10000, kMaxObservables = 10, kMaxSystematics = 100, kMaxCRVMatches = 30
  };

  // Run1B: time cluster / line seed collections (a job can fill several of each, under different
  // output branch names -- see rooutil::Event::TimeClusterCollectionNames()/LineSeedCollectionNames())
  enum {kMaxTimeClusters = 500, kMaxLineSeeds = 500, kMaxTCCollections = 10, kMaxLSCollections = 10};

  // Run1B reco species: each has its own time cluster finder -> line finder -> KinematicLine fit
  // chain (Production/JobConfig/recoMC/NoFieldRun1B.fcl), stored under the output branch names
  // below (EventNtuple/fcl/from_mcs-Run1B.fcl). The tracks of all three are merged into the one
  // trk branch (MergeKKLines), so they're told apart by fit hypothesis.
  //   electron: CalTimeClusterFinder       -> LineFinder       -> KKLine       (e-)
  //   proton  : ProtonCalTimeClusterFinder -> ProtonLineFinder -> ProtonKKLine (p)
  //   cosmic  : TZClusterFinder            -> CosmicLineFinder -> CosmicKKLine (mu)
  enum {kElectron = 0, kProton = 1, kCosmic = 2, kNSpecies = 3};
  static constexpr const char* kSpeciesTimeClusters[kNSpecies] = {"timeclusters", "protontimeclusters", "tztimeclusters"};
  static constexpr const char* kSpeciesLineSeeds   [kNSpecies] = {"lineseeds"   , "protonlineseeds"   , "cosmiclineseeds"};
  static constexpr int         kSpeciesFitPDG      [kNSpecies] = {11            , 2212                , 13};

  // Track selection info
  enum {kMaxTrackIDs = 20};
  // track selection bits
  enum {
    kP = 0, kRMax = 1, kTrkQual = 2, kT0 = 3, kFitCon = 4,
    kClusterE = 5, kD0 = 6, kTDip = 7, kT0Loose = 8, kCosTheta = 9,
    kUpstream = 10, kPID = 11, kFitHyp = 12, kCosmicID = 13, kTZSlope = 14,
    kCRV = 15, kMultiTrk = 16, kTrkPID = 17,
    kOPA = 18, kTSDA = 19, kSTBoundary = 20, kSTInter = 21,
    kT0Err = 22, kNActive = 23,
    kTrigger = 24, // event-level APR/CPR trigger; only set on the N-1 copies of the ID in ConvAna
    kT0Tight = 25, // t0 > 540 ns (Run 1A final selection); only set on the N-1 copies of the ID in ConvAna
    kMC = 30
  };

  // Set offsets
  enum { kCRVVetoOffset = 1000, kTimeCutOffset = 2000, kChargeOffset = 4000 }; // control region offsets

  // Track fit parametrization, derived from which trksegpars_* branch is populated for a track.
  // Run1B (straight-line, field-off) tracks are KinematicLine; standard Run-1A tracks are LoopHelix.
  enum class FitType {kUnknown, kLoopHelix, kCentralHelix, kKinematicLine};

  // Particle data
  static double ParticleMass(const int pdg) {
    const int abs_pdg(std::abs(pdg));
    double mass = 0.;
    switch(abs_pdg) { //FIXME: Load a particle data table, copied from GlobalConstantsService/data/ParticleList.txt
    case      0 :/*              geantino */ mass =           0 ; break;
    case     -1 :/*          anti_d_quark */ mass =         330 ; break;
    case      1 :/*               d_quark */ mass =         330 ; break;
    case     -2 :/*          anti_u_quark */ mass =         330 ; break;
    case      2 :/*               u_quark */ mass =         330 ; break;
    case     -3 :/*          anti_s_quark */ mass =         500 ; break;
    case      3 :/*               s_quark */ mass =         500 ; break;
    case     -4 :/*          anti_c_quark */ mass =        1500 ; break;
    case      4 :/*               c_quark */ mass =        1500 ; break;
    case     -5 :/*          anti_b_quark */ mass =        4800 ; break;
    case      5 :/*               b_quark */ mass =        4800 ; break;
    case     -6 :/*          anti_t_quark */ mass =      175000 ; break;
    case      6 :/*               t_quark */ mass =      175000 ; break;
    case     -7 :/*               anti_b' */ mass =      400000 ; break;
    case      7 :/*                    b' */ mass =      400000 ; break;
    case     -8 :/*               anti_t' */ mass =      400000 ; break;
    case      8 :/*                    t' */ mass =      400000 ; break;
    case    -11 :/*                    e+ */ mass = 0.510998910 ; break;
    case     11 :/*                    e- */ mass = 0.510998910 ; break;
    case    -12 :/*             anti_nu_e */ mass =           0 ; break;
    case     12 :/*                  nu_e */ mass =           0 ; break;
    case    -13 :/*                   mu+ */ mass =  105.658367 ; break;
    case     13 :/*                   mu- */ mass =  105.658367 ; break;
    case    -14 :/*            anti_nu_mu */ mass =           0 ; break;
    case     14 :/*                 nu_mu */ mass =           0 ; break;
    case    -15 :/*                  tau+ */ mass =     1776.84 ; break;
    case     15 :/*                  tau- */ mass =     1776.84 ; break;
    case    -16 :/*           anti_nu_tau */ mass =           0 ; break;
    case     16 :/*                nu_tau */ mass =           0 ; break;
    case    -17 :/*                 tau'+ */ mass =      400000 ; break;
    case     17 :/*                 tau'- */ mass =      400000 ; break;
    case    -18 :/*          anti_nu_tau' */ mass =           0 ; break;
    case     18 :/*               nu_tau' */ mass =           0 ; break;
    case     21 :/*                 gluon */ mass =           0 ; break;
    case     22 :/*                 gamma */ mass =           0 ; break;
    case     23 :/*                    Z0 */ mass =     91187.6 ; break;
    case    -24 :/*                    W- */ mass =       80398 ; break;
    case     24 :/*                    W+ */ mass =       80398 ; break;
    case     25 :/*                  H_10 */ mass =      115000 ; break;
    case     32 :/*                  Z_20 */ mass =      500000 ; break;
    case     33 :/*                  Z_30 */ mass =      900000 ; break;
    case    -34 :/*                  W_2- */ mass =      500000 ; break;
    case     34 :/*                  W_2+ */ mass =      500000 ; break;
    case     35 :/*                  H_20 */ mass =      300000 ; break;
    case     36 :/*                  H_30 */ mass =      300000 ; break;
    case    -37 :/*                    H- */ mass =      300000 ; break;
    case     37 :/*                    H+ */ mass =      300000 ; break;
    case     39 :/*                     G */ mass =           0 ; break;
    case    -41 :/*               anti_R0 */ mass =       5e+06 ; break;
    case     41 :/*                    R0 */ mass =       5e+06 ; break;
    case    -42 :/*             anti_LQ_c */ mass =      200000 ; break;
    case     42 :/*                  LQ_c */ mass =      200000 ; break;
    case     81 :/* generator-specific+81 */ mass =           0 ; break;
    case    -82 :/* generator-specific-82 */ mass =           0 ; break;
    case     82 :/* generator-specific+82 */ mass =           0 ; break;
    case     83 :/* generator-specific+83 */ mass =        1000 ; break;
    case    -84 :/* generator-specific-84 */ mass =        2000 ; break;
    case     84 :/* generator-specific+84 */ mass =        2000 ; break;
    case    -85 :/* generator-specific-85 */ mass =        5000 ; break;
    case     85 :/* generator-specific+85 */ mass =        5000 ; break;
    case     88 :/* generator-specific+88 */ mass =           0 ; break;
    case     90 :/* generator-specific+90 */ mass =           0 ; break;
    case     91 :/* generator-specific+91 */ mass =           0 ; break;
    case     92 :/* generator-specific+92 */ mass =           0 ; break;
    case     93 :/* generator-specific+93 */ mass =           0 ; break;
    case     94 :/* generator-specific+94 */ mass =           0 ; break;
    case     95 :/* generator-specific+95 */ mass =           0 ; break;
    case     96 :/* generator-specific+96 */ mass =           0 ; break;
    case     97 :/* generator-specific+97 */ mass =           0 ; break;
    case     98 :/* generator-specific+98 */ mass =           0 ; break;
    case     99 :/* generator-specific+99 */ mass =           0 ; break;
    case    110 :/*               reggeon */ mass =           0 ; break;
    case    111 :/*                   pi0 */ mass =    134.9766 ; break;
    case    113 :/*                  rho0 */ mass =      775.49 ; break;
    case    115 :/*             a2(1320)0 */ mass =      1318.3 ; break;
    case    130 :/*                kaon0L */ mass =     497.614 ; break;
    case   -211 :/*                   pi- */ mass =   139.57018 ; break;
    case    211 :/*                   pi+ */ mass =   139.57018 ; break;
    case   -213 :/*                  rho- */ mass =      775.49 ; break;
    case    213 :/*                  rho+ */ mass =      775.49 ; break;
    case   -215 :/*             a2(1320)- */ mass =      1318.3 ; break;
    case    215 :/*             a2(1320)+ */ mass =      1318.3 ; break;
    case    221 :/*                   eta */ mass =     547.853 ; break;
    case    223 :/*                 omega */ mass =      782.65 ; break;
    case    225 :/*              f2(1270) */ mass =      1275.1 ; break;
    case    310 :/*                kaon0S */ mass =     497.614 ; break;
    case   -311 :/*            anti_kaon0 */ mass =     497.614 ; break;
    case    311 :/*                 kaon0 */ mass =     497.614 ; break;
    case   -313 :/*          anti_k_star0 */ mass =         896 ; break;
    case    313 :/*               k_star0 */ mass =         896 ; break;
    case   -315 :/*   anti_k2_star(1430)0 */ mass =      1432.4 ; break;
    case    315 :/*        k2_star(1430)0 */ mass =      1432.4 ; break;
    case   -321 :/*                 kaon- */ mass =     493.677 ; break;
    case    321 :/*                 kaon+ */ mass =     493.677 ; break;
    case   -323 :/*               k_star- */ mass =      891.66 ; break;
    case    323 :/*               k_star+ */ mass =      891.66 ; break;
    case   -325 :/*        k2_star(1430)- */ mass =      1425.6 ; break;
    case    325 :/*        k2_star(1430)+ */ mass =      1425.6 ; break;
    case    331 :/*             eta_prime */ mass =      957.66 ; break;
    case    333 :/*                   phi */ mass =     1019.46 ; break;
    case    335 :/*        f2_prime(1525) */ mass =        1525 ; break;
    case   -411 :/*                    D- */ mass =     1869.62 ; break;
    case    411 :/*                    D+ */ mass =     1869.62 ; break;
    case   -413 :/*             D*(2010)- */ mass =     2010.27 ; break;
    case    413 :/*             D*(2010)+ */ mass =     2010.27 ; break;
    case   -415 :/*           D*_2(2460)- */ mass =      2460.1 ; break;
    case    415 :/*           D*_2(2460)+ */ mass =      2460.1 ; break;
    case   -421 :/*               anti_D0 */ mass =     1864.84 ; break;
    case    421 :/*                    D0 */ mass =     1864.84 ; break;
    case   -423 :/*        anti_D*(2007)0 */ mass =     2006.97 ; break;
    case    423 :/*             D*(2007)0 */ mass =     2006.97 ; break;
    case   -425 :/*      anti_D*_2(2460)0 */ mass =      2461.1 ; break;
    case    425 :/*           D*_2(2460)0 */ mass =      2461.1 ; break;
    case   -431 :/*                   Ds- */ mass =     1968.49 ; break;
    case    431 :/*                   Ds+ */ mass =     1968.49 ; break;
    case   -433 :/*                 D*_s- */ mass =      2112.3 ; break;
    case    433 :/*                 D*_s+ */ mass =      2112.3 ; break;
    case   -435 :/*          D*_s2(2573)- */ mass =      2572.6 ; break;
    case    435 :/*          D*_s2(2573)+ */ mass =      2572.6 ; break;
    case    441 :/*                  etac */ mass =      2980.3 ; break;
    case    443 :/*                 J/psi */ mass =     3096.92 ; break;
    case    445 :/*            chi_c2(1P) */ mass =      3556.2 ; break;
    case   -511 :/*               anti_B0 */ mass =     5279.53 ; break;
    case    511 :/*                    B0 */ mass =     5279.53 ; break;
    case   -513 :/*              anti_B*0 */ mass =      5325.1 ; break;
    case    513 :/*                   B*0 */ mass =      5325.1 ; break;
    case   -515 :/*            anti_B*_20 */ mass =      5746.9 ; break;
    case    515 :/*                 B*_20 */ mass =      5746.9 ; break;
    case   -521 :/*                    B- */ mass =     5279.15 ; break;
    case    521 :/*                    B+ */ mass =     5279.15 ; break;
    case   -523 :/*                   B*- */ mass =      5325.1 ; break;
    case    523 :/*                   B*+ */ mass =      5325.1 ; break;
    case   -525 :/*                 B*_2- */ mass =      5746.9 ; break;
    case    525 :/*                 B*_2+ */ mass =      5746.9 ; break;
    case   -531 :/*              anti_Bs0 */ mass =      5366.3 ; break;
    case    531 :/*                   Bs0 */ mass =      5366.3 ; break;
    case   -533 :/*            anti_B*_s0 */ mass =      5412.8 ; break;
    case    533 :/*                 B*_s0 */ mass =      5412.8 ; break;
    case   -535 :/*           anti_B*_s20 */ mass =      5839.7 ; break;
    case    535 :/*                B*_s20 */ mass =      5839.7 ; break;
    case   -541 :/*                   Bc- */ mass =        6276 ; break;
    case    541 :/*                   Bc+ */ mass =        6276 ; break;
    case   -543 :/*                 B*_c- */ mass =        6602 ; break;
    case    543 :/*                 B*_c+ */ mass =        6602 ; break;
    case   -545 :/*                B*_c2- */ mass =        7350 ; break;
    case    545 :/*                B*_c2+ */ mass =        7350 ; break;
    case    551 :/*             eta_b(1S) */ mass =        9400 ; break;
    case    553 :/*               Upsilon */ mass =      9460.3 ; break;
    case    555 :/*            chi_b2(1P) */ mass =      9912.2 ; break;
    case    990 :/*               pomeron */ mass =           0 ; break;
    case  -1103 :/*      anti_dd1_diquark */ mass =      771.33 ; break;
    case   1103 :/*           dd1_diquark */ mass =      771.33 ; break;
    case  -1114 :/*           anti_delta+ */ mass =        1232 ; break;
    case   1114 :/*                delta- */ mass =        1232 ; break;
    case  -2101 :/*      anti_ud0_diquark */ mass =      579.33 ; break;
    case   2101 :/*           ud0_diquark */ mass =      579.33 ; break;
    case  -2103 :/*      anti_ud1_diquark */ mass =      771.33 ; break;
    case   2103 :/*           ud1_diquark */ mass =      771.33 ; break;
    case  -2112 :/*          anti_neutron */ mass =   939.56536 ; break;
    case   2112 :/*               neutron */ mass =   939.56536 ; break;
    case  -2114 :/*           anti_delta0 */ mass =        1232 ; break;
    case   2114 :/*                delta0 */ mass =        1232 ; break;
    case  -2203 :/*      anti_uu1_diquark */ mass =      771.33 ; break;
    case   2203 :/*           uu1_diquark */ mass =      771.33 ; break;
    case  -2212 :/*           anti_proton */ mass =   938.27203 ; break;
    case   2212 :/*                proton */ mass =   938.27203 ; break;
    case  -2214 :/*           anti_delta- */ mass =        1232 ; break;
    case   2214 :/*                delta+ */ mass =        1232 ; break;
    case  -2224 :/*          anti_delta-- */ mass =        1232 ; break;
    case   2224 :/*               delta++ */ mass =        1232 ; break;
    case  -3101 :/*      anti_sd0_diquark */ mass =      804.73 ; break;
    case   3101 :/*           sd0_diquark */ mass =      804.73 ; break;
    case  -3103 :/*      anti_sd1_diquark */ mass =      929.53 ; break;
    case   3103 :/*           sd1_diquark */ mass =      929.53 ; break;
    case  -3112 :/*           anti_sigma+ */ mass =     1197.45 ; break;
    case   3112 :/*                sigma- */ mass =     1197.45 ; break;
    case  -3114 :/*     anti_sigma(1385)+ */ mass =      1387.2 ; break;
    case   3114 :/*          sigma(1385)- */ mass =      1387.2 ; break;
    case  -3122 :/*           anti_lambda */ mass =     1115.68 ; break;
    case   3122 :/*                lambda */ mass =     1115.68 ; break;
    case  -3201 :/*      anti_su0_diquark */ mass =      804.73 ; break;
    case   3201 :/*           su0_diquark */ mass =      804.73 ; break;
    case  -3203 :/*      anti_su1_diquark */ mass =      929.53 ; break;
    case   3203 :/*           su1_diquark */ mass =      929.53 ; break;
    case  -3212 :/*           anti_sigma0 */ mass =     1192.64 ; break;
    case   3212 :/*                sigma0 */ mass =     1192.64 ; break;
    case  -3214 :/*     anti_sigma(1385)0 */ mass =      1383.7 ; break;
    case   3214 :/*          sigma(1385)0 */ mass =      1383.7 ; break;
    case  -3222 :/*           anti_sigma- */ mass =     1189.37 ; break;
    case   3222 :/*                sigma+ */ mass =     1189.37 ; break;
    case  -3224 :/*     anti_sigma(1385)- */ mass =      1382.8 ; break;
    case   3224 :/*          sigma(1385)+ */ mass =      1382.8 ; break;
    case  -3303 :/*      anti_ss1_diquark */ mass =     1093.61 ; break;
    case   3303 :/*           ss1_diquark */ mass =     1093.61 ; break;
    case  -3312 :/*              anti_xi+ */ mass =     1321.71 ; break;
    case   3312 :/*                   xi- */ mass =     1321.71 ; break;
    case  -3314 :/*        anti_xi(1530)+ */ mass =        1535 ; break;
    case   3314 :/*             xi(1530)- */ mass =        1535 ; break;
    case  -3322 :/*              anti_xi0 */ mass =     1314.86 ; break;
    case   3322 :/*                   xi0 */ mass =     1314.86 ; break;
    case  -3324 :/*        anti_xi(1530)0 */ mass =      1531.8 ; break;
    case   3324 :/*             xi(1530)0 */ mass =      1531.8 ; break;
    case  -3334 :/*           anti_omega+ */ mass =     1672.45 ; break;
    case   3334 :/*                omega- */ mass =     1672.45 ; break;
    case  -4101 :/*      anti_cd0_diquark */ mass =     1969.08 ; break;
    case   4101 :/*           cd0_diquark */ mass =     1969.08 ; break;
    case  -4103 :/*      anti_cd1_diquark */ mass =     2008.08 ; break;
    case   4103 :/*           cd1_diquark */ mass =     2008.08 ; break;
    case  -4112 :/*         anti_sigma_c0 */ mass =     2453.76 ; break;
    case   4112 :/*              sigma_c0 */ mass =     2453.76 ; break;
    case  -4114 :/*        anti_Sigma*_c0 */ mass =        2518 ; break;
    case   4114 :/*             Sigma*_c0 */ mass =        2518 ; break;
    case  -4122 :/*        anti_lambda_c- */ mass =     2286.46 ; break;
    case   4122 :/*             lambda_c+ */ mass =     2286.46 ; break;
    case  -4132 :/*            anti_xi_c0 */ mass =        2471 ; break;
    case   4132 :/*                 xi_c0 */ mass =        2471 ; break;
    case  -4201 :/*      anti_cu0_diquark */ mass =     1969.08 ; break;
    case   4201 :/*           cu0_diquark */ mass =     1969.08 ; break;
    case  -4203 :/*      anti_cu1_diquark */ mass =     2008.08 ; break;
    case   4203 :/*           cu1_diquark */ mass =     2008.08 ; break;
    case  -4212 :/*         anti_sigma_c- */ mass =      2452.9 ; break;
    case   4212 :/*              sigma_c+ */ mass =      2452.9 ; break;
    case  -4214 :/*        anti_Sigma*_c- */ mass =      2517.5 ; break;
    case   4214 :/*             Sigma*_c+ */ mass =      2517.5 ; break;
    case  -4222 :/*        anti_sigma_c-- */ mass =     2454.02 ; break;
    case   4222 :/*             sigma_c++ */ mass =     2454.02 ; break;
    case  -4224 :/*       anti_Sigma*_c-- */ mass =      2518.4 ; break;
    case   4224 :/*            Sigma*_c++ */ mass =      2518.4 ; break;
    case  -4232 :/*            anti_xi_c- */ mass =      2467.9 ; break;
    case   4232 :/*                 xi_c+ */ mass =      2467.9 ; break;
    case  -4301 :/*      anti_cs0_diquark */ mass =     2154.32 ; break;
    case   4301 :/*           cs0_diquark */ mass =     2154.32 ; break;
    case  -4303 :/*      anti_cs1_diquark */ mass =     2179.67 ; break;
    case   4303 :/*           cs1_diquark */ mass =     2179.67 ; break;
    case  -4312 :/*           anti_Xi'_c0 */ mass =        2578 ; break;
    case   4312 :/*                Xi'_c0 */ mass =        2578 ; break;
    case  -4314 :/*           anti_Xi*_c0 */ mass =      2646.1 ; break;
    case   4314 :/*                Xi*_c0 */ mass =      2646.1 ; break;
    case  -4322 :/*           anti_Xi'_c- */ mass =      2575.7 ; break;
    case   4322 :/*                Xi'_c+ */ mass =      2575.7 ; break;
    case  -4324 :/*           anti_Xi*_c- */ mass =      2646.6 ; break;
    case   4324 :/*                Xi*_c+ */ mass =      2646.6 ; break;
    case  -4332 :/*         anti_omega_c0 */ mass =      2697.5 ; break;
    case   4332 :/*              omega_c0 */ mass =      2697.5 ; break;
    case  -4334 :/*        anti_Omega*_c0 */ mass =      2768.3 ; break;
    case   4334 :/*             Omega*_c0 */ mass =      2768.3 ; break;
    case  -4403 :/*      anti_cc1_diquark */ mass =     3275.31 ; break;
    case   4403 :/*           cc1_diquark */ mass =     3275.31 ; break;
    case  -4412 :/*           anti_Xi_cc- */ mass =     3597.98 ; break;
    case   4412 :/*                Xi_cc+ */ mass =     3597.98 ; break;
    case  -4414 :/*          anti_Xi*_cc- */ mass =     3656.48 ; break;
    case   4414 :/*               Xi*_cc+ */ mass =     3656.48 ; break;
    case  -4422 :/*          anti_Xi_cc-- */ mass =     3597.98 ; break;
    case   4422 :/*               Xi_cc++ */ mass =     3597.98 ; break;
    case  -4424 :/*         anti_Xi*_cc-- */ mass =     3656.48 ; break;
    case   4424 :/*              Xi*_cc++ */ mass =     3656.48 ; break;
    case  -4432 :/*        anti_Omega_cc- */ mass =     3786.63 ; break;
    case   4432 :/*             Omega_cc+ */ mass =     3786.63 ; break;
    case  -4434 :/*       anti_Omega*_cc- */ mass =     3824.66 ; break;
    case   4434 :/*            Omega*_cc+ */ mass =     3824.66 ; break;
    case  -4444 :/*     anti_Omega*_ccc-- */ mass =     4915.94 ; break;
    case   4444 :/*          Omega*_ccc++ */ mass =     4915.94 ; break;
    case  -5101 :/*      anti_bd0_diquark */ mass =     5388.97 ; break;
    case   5101 :/*           bd0_diquark */ mass =     5388.97 ; break;
    case  -5103 :/*      anti_bd1_diquark */ mass =     5401.45 ; break;
    case   5103 :/*           bd1_diquark */ mass =     5401.45 ; break;
    case  -5112 :/*         anti_sigma_b+ */ mass =      5815.2 ; break;
    case   5112 :/*              sigma_b- */ mass =      5815.2 ; break;
    case  -5114 :/*        anti_Sigma*_b+ */ mass =      5836.4 ; break;
    case   5114 :/*             Sigma*_b- */ mass =      5836.4 ; break;
    case  -5122 :/*         anti_lambda_b */ mass =      5620.2 ; break;
    case   5122 :/*              lambda_b */ mass =      5620.2 ; break;
    case  -5132 :/*            anti_xi_b+ */ mass =      5792.4 ; break;
    case   5132 :/*                 xi_b- */ mass =      5792.4 ; break;
    case  -5142 :/*           anti_Xi_bc0 */ mass =     7005.75 ; break;
    case   5142 :/*                Xi_bc0 */ mass =     7005.75 ; break;
    case  -5201 :/*      anti_bu0_diquark */ mass =     5388.97 ; break;
    case   5201 :/*           bu0_diquark */ mass =     5388.97 ; break;
    case  -5203 :/*      anti_bu1_diquark */ mass =     5401.45 ; break;
    case   5203 :/*           bu1_diquark */ mass =     5401.45 ; break;
    case  -5212 :/*         anti_sigma_b0 */ mass =      5807.8 ; break;
    case   5212 :/*              sigma_b0 */ mass =      5807.8 ; break;
    case  -5214 :/*        anti_Sigma*_b0 */ mass =        5829 ; break;
    case   5214 :/*             Sigma*_b0 */ mass =        5829 ; break;
    case  -5222 :/*         anti_sigma_b- */ mass =      5807.8 ; break;
    case   5222 :/*              sigma_b+ */ mass =      5807.8 ; break;
    case  -5224 :/*        anti_Sigma*_b- */ mass =        5829 ; break;
    case   5224 :/*             Sigma*_b+ */ mass =        5829 ; break;
    case  -5232 :/*            anti_xi_b0 */ mass =      5792.4 ; break;
    case   5232 :/*                 xi_b0 */ mass =      5792.4 ; break;
    case  -5242 :/*           anti_Xi_bc- */ mass =     7005.75 ; break;
    case   5242 :/*                Xi_bc+ */ mass =     7005.75 ; break;
    case  -5301 :/*      anti_bs0_diquark */ mass =     5567.25 ; break;
    case   5301 :/*           bs0_diquark */ mass =     5567.25 ; break;
    case  -5303 :/*      anti_bs1_diquark */ mass =     5575.36 ; break;
    case   5303 :/*           bs1_diquark */ mass =     5575.36 ; break;
    case  -5312 :/*           anti_Xi'_b+ */ mass =        5960 ; break;
    case   5312 :/*                Xi'_b- */ mass =        5960 ; break;
    case  -5314 :/*           anti_Xi*_b+ */ mass =        5970 ; break;
    case   5314 :/*                Xi*_b- */ mass =        5970 ; break;
    case  -5322 :/*           anti_Xi'_b0 */ mass =        5960 ; break;
    case   5322 :/*                Xi'_b0 */ mass =        5960 ; break;
    case  -5324 :/*           anti_Xi*_b0 */ mass =        5970 ; break;
    case   5324 :/*                Xi*_b0 */ mass =        5970 ; break;
    case  -5332 :/*         anti_omega_b+ */ mass =        6120 ; break;
    case   5332 :/*              omega_b- */ mass =        6120 ; break;
    case  -5334 :/*        anti_Omega*_b+ */ mass =        6130 ; break;
    case   5334 :/*             Omega*_b- */ mass =        6130 ; break;
    case  -5342 :/*        anti_Omega_bc0 */ mass =     7190.99 ; break;
    case   5342 :/*             Omega_bc0 */ mass =     7190.99 ; break;
    case  -5401 :/*      anti_bc0_diquark */ mass =     6671.43 ; break;
    case   5401 :/*           bc0_diquark */ mass =     6671.43 ; break;
    case  -5403 :/*      anti_bc1_diquark */ mass =     6673.97 ; break;
    case   5403 :/*           bc1_diquark */ mass =     6673.97 ; break;
    case  -5412 :/*          anti_Xi'_bc0 */ mass =     7037.24 ; break;
    case   5412 :/*               Xi'_bc0 */ mass =     7037.24 ; break;
    case  -5414 :/*          anti_Xi*_bc0 */ mass =      7048.5 ; break;
    case   5414 :/*               Xi*_bc0 */ mass =      7048.5 ; break;
    case  -5422 :/*          anti_Xi'_bc- */ mass =     7037.24 ; break;
    case   5422 :/*               Xi'_bc+ */ mass =     7037.24 ; break;
    case  -5424 :/*          anti_Xi*_bc- */ mass =      7048.5 ; break;
    case   5424 :/*               Xi*_bc+ */ mass =      7048.5 ; break;
    case  -5432 :/*       anti_Omega'_bc0 */ mass =     7211.01 ; break;
    case   5432 :/*            Omega'_bc0 */ mass =     7211.01 ; break;
    case  -5434 :/*       anti_Omega*_bc0 */ mass =        7219 ; break;
    case   5434 :/*            Omega*_bc0 */ mass =        7219 ; break;
    case  -5442 :/*       anti_Omega_bcc- */ mass =     8309.45 ; break;
    case   5442 :/*            Omega_bcc+ */ mass =     8309.45 ; break;
    case  -5444 :/*      anti_Omega*_bcc- */ mass =     8313.25 ; break;
    case   5444 :/*           Omega*_bcc+ */ mass =     8313.25 ; break;
    case  -5503 :/*      anti_bb1_diquark */ mass =     10073.5 ; break;
    case   5503 :/*           bb1_diquark */ mass =     10073.5 ; break;
    case  -5512 :/*           anti_Xi_bb+ */ mass =     10422.7 ; break;
    case   5512 :/*                Xi_bb- */ mass =     10422.7 ; break;
    case  -5514 :/*          anti_Xi*_bb+ */ mass =     10441.4 ; break;
    case   5514 :/*               Xi*_bb- */ mass =     10441.4 ; break;
    case  -5522 :/*           anti_Xi_bb0 */ mass =     10422.7 ; break;
    case   5522 :/*                Xi_bb0 */ mass =     10422.7 ; break;
    case  -5524 :/*          anti_Xi*_bb0 */ mass =     10441.4 ; break;
    case   5524 :/*               Xi*_bb0 */ mass =     10441.4 ; break;
    case  -5532 :/*        anti_Omega_bb+ */ mass =     10602.1 ; break;
    case   5532 :/*             Omega_bb- */ mass =     10602.1 ; break;
    case  -5534 :/*       anti_Omega*_bb+ */ mass =     10614.3 ; break;
    case   5534 :/*            Omega*_bb- */ mass =     10614.3 ; break;
    case  -5542 :/*       anti_Omega_bbc0 */ mass =     11707.7 ; break;
    case   5542 :/*            Omega_bbc0 */ mass =     11707.7 ; break;
    case  -5544 :/*      anti_Omega*_bbc0 */ mass =     11711.5 ; break;
    case   5544 :/*           Omega*_bbc0 */ mass =     11711.5 ; break;
    case  -5554 :/*      anti_Omega*_bbb+ */ mass =     15110.6 ; break;
    case   5554 :/*           Omega*_bbb- */ mass =     15110.6 ; break;
    case  10113 :/*             b1(1235)0 */ mass =      1229.5 ; break;
    case -10213 :/*             b1(1235)- */ mass =      1229.5 ; break;
    case  10213 :/*             b1(1235)+ */ mass =      1229.5 ; break;
    case  10221 :/*             f_0(1370) */ mass =        1400 ; break;
    case  10223 :/*              h1(1170) */ mass =        1170 ; break;
    case -10311 :/*   anti_k0_star(1430)0 */ mass =        1420 ; break;
    case  10311 :/*        k0_star(1430)0 */ mass =        1420 ; break;
    case -10313 :/*        anti_k1(1270)0 */ mass =        1272 ; break;
    case  10313 :/*             k1(1270)0 */ mass =        1272 ; break;
    case -10321 :/*        k0_star(1430)- */ mass =        1420 ; break;
    case  10321 :/*        k0_star(1430)+ */ mass =        1420 ; break;
    case -10323 :/*             k1(1270)- */ mass =        1272 ; break;
    case  10323 :/*             k1(1270)+ */ mass =        1272 ; break;
    case  10333 :/*              h1(1380) */ mass =        1400 ; break;
    case -10411 :/*           D*_0(2400)- */ mass =        2272 ; break;
    case  10411 :/*           D*_0(2400)+ */ mass =        2272 ; break;
    case -10413 :/*            D_1(2420)- */ mass =        2424 ; break;
    case  10413 :/*            D_1(2420)+ */ mass =        2424 ; break;
    case -10421 :/*      anti_D*_0(2400)0 */ mass =        2272 ; break;
    case  10421 :/*           D*_0(2400)0 */ mass =        2272 ; break;
    case -10423 :/*       anti_D_1(2420)0 */ mass =      2422.3 ; break;
    case  10423 :/*            D_1(2420)0 */ mass =      2422.3 ; break;
    case -10431 :/*          D*_s0(2317)- */ mass =      2317.8 ; break;
    case  10431 :/*          D*_s0(2317)+ */ mass =      2317.8 ; break;
    case -10433 :/*           D_s1(2536)- */ mass =      2535.3 ; break;
    case  10433 :/*           D_s1(2536)+ */ mass =      2535.3 ; break;
    case  10441 :/*            chi_c0(1P) */ mass =     3414.75 ; break;
    case  10443 :/*                hc(1P) */ mass =     3525.93 ; break;
    case -10511 :/*            anti_B*_00 */ mass =        5680 ; break;
    case  10511 :/*                 B*_00 */ mass =        5680 ; break;
    case -10513 :/*          anti_B_1(L)0 */ mass =        5730 ; break;
    case  10513 :/*               B_1(L)0 */ mass =        5730 ; break;
    case -10521 :/*                 B*_0- */ mass =        5680 ; break;
    case  10521 :/*                 B*_0+ */ mass =        5680 ; break;
    case -10523 :/*               B_1(L)- */ mass =        5730 ; break;
    case  10523 :/*               B_1(L)+ */ mass =        5730 ; break;
    case -10531 :/*           anti_B*_s00 */ mass =        5920 ; break;
    case  10531 :/*                B*_s00 */ mass =        5920 ; break;
    case -10533 :/*         anti_B_s1(L)0 */ mass =        5970 ; break;
    case  10533 :/*              B_s1(L)0 */ mass =        5970 ; break;
    case -10541 :/*                B*_c0- */ mass =        7250 ; break;
    case  10541 :/*                B*_c0+ */ mass =        7250 ; break;
    case -10543 :/*              B_c1(L)- */ mass =        7300 ; break;
    case  10543 :/*              B_c1(L)+ */ mass =        7300 ; break;
    case  10551 :/*            chi_b0(1P) */ mass =      9859.4 ; break;
    case  10553 :/*               h_b(1P) */ mass =        9875 ; break;
    case  20113 :/*             a1(1260)0 */ mass =        1230 ; break;
    case -20213 :/*             a1(1260)- */ mass =        1230 ; break;
    case  20213 :/*             a1(1260)+ */ mass =        1230 ; break;
    case  20223 :/*              f1(1285) */ mass =      1281.8 ; break;
    case -20313 :/*        anti_k1(1400)0 */ mass =        1403 ; break;
    case  20313 :/*             k1(1400)0 */ mass =        1403 ; break;
    case -20323 :/*             k1(1400)- */ mass =        1403 ; break;
    case  20323 :/*             k1(1400)+ */ mass =        1403 ; break;
    case  20333 :/*              f1(1420) */ mass =      1426.4 ; break;
    case -20413 :/*               D_1(H)- */ mass =        2372 ; break;
    case  20413 :/*               D_1(H)+ */ mass =        2372 ; break;
    case -20423 :/*       anti_D_1(2430)0 */ mass =        2372 ; break;
    case  20423 :/*            D_1(2430)0 */ mass =        2372 ; break;
    case -20433 :/*           D_s1(2460)- */ mass =      2459.6 ; break;
    case  20433 :/*           D_s1(2460)+ */ mass =      2459.6 ; break;
    case  20443 :/*            chi_c1(1P) */ mass =     3510.66 ; break;
    case -20513 :/*          anti_B_1(H)0 */ mass =        5780 ; break;
    case  20513 :/*               B_1(H)0 */ mass =        5780 ; break;
    case -20523 :/*               B_1(H)- */ mass =        5780 ; break;
    case  20523 :/*               B_1(H)+ */ mass =        5780 ; break;
    case -20533 :/*         anti_B_s1(H)0 */ mass =        6020 ; break;
    case  20533 :/*              B_s1(H)0 */ mass =        6020 ; break;
    case -20543 :/*              B_c1(H)- */ mass =        7300 ; break;
    case  20543 :/*              B_c1(H)+ */ mass =        7300 ; break;
    case  20553 :/*            chi_b1(1P) */ mass =      9892.8 ; break;
    case 100441 :/*             eta_c(2S) */ mass =        3637 ; break;
    case 100443 :/*               psi(2S) */ mass =     3686.09 ; break;
    case 100553 :/*           Upsilon(2S) */ mass =     10023.3 ; break;
    default:
      printf("%s: Unknown PDG value %i!\n", __func__, pdg);
      mass = 0.; break;
    }
    return mass;
  }
}
#endif
