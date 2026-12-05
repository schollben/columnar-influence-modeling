# Verified bibliography (S2, 2026-12-05)

Scope: shared foundations, Q1 (Cross-Dominance vs modular activity), and the Smith-lab papers that set parameter ranges for S3. Q2/Q3 items not yet verified are listed at the end.

**Verification.** Each entry marked ✓ was checked on 2026-12-05 against a registry record (Crossref or OpenAlex, by DOI) or the article's PMC/publisher page: authors, year, title, journal, volume, pages all match. "Ref" gives the number in the paper's main text (M) or SI (S) where it is cited there. Values quoted in other `lit/` files come from reading the PMC full text; they were extracted by an automated reader, so confirm each against the figure or table before it becomes a model parameter (S3).

Three DOIs recalled from memory were wrong and are corrected here (Wilson 2018, Wilson 2017, Sadeh & Clopath PNAS). Nothing below rests on memory alone.

## Paper being followed up
- Scholl lab with Kaschube group, "Single-cell optogenetic perturbations reveal stimulus-dependent network interactions" (in revision). Local copies `papers/`. Code: Zenodo doi 10.5281/zenodo.23123963 (vendored).

## A. Foundations: SSN, inhibition stabilization, balance
| | Reference | DOI | Ref | What it constrains here |
|---|---|---|---|---|
| ✓ | Ahmadian Y, Rubin DB, Miller KD (2013) Analysis of the stabilized supralinear network. *Neural Comput* 25:1994–2037 | 10.1162/NECO_a_00472 | M25 | Fixed points and gains of power-law E–I nets; Phase 2 ρE(c), ρI(c) |
| ✓ | Rubin DB, Van Hooser SD, Miller KD (2015) The stabilized supralinear network: a unifying circuit motif underlying multi-input integration in sensory cortex. *Neuron* 85:402–417 | 10.1016/j.neuron.2014.12.026 | M2, S11 | Contrast-dependent switch from facilitation to suppression; spatial SSN template |
| ✓ | Ahmadian Y, Miller KD (2021) What is the dynamical regime of cerebral cortex? *Neuron* 109:3373–3391 | 10.1016/j.neuron.2021.07.031 | – | Loose vs tight balance; why weight scaling matters for the Phase 4 spiking build |
| ✓ | Tsodyks MV, Skaggs WE, Sejnowski TJ, McNaughton BL (1997) Paradoxical effects of external modulation of inhibitory interneurons. *J Neurosci* 17:4382–4388 | 10.1523/JNEUROSCI.17-11-04382.1997 | M26 | ISN definition and paradoxical I response |
| ✓ | Ozeki H, Finn IM, Schaffer ES, Miller KD, Ferster D (2009) Inhibitory stabilization of the cortical network underlies visual surround suppression. *Neuron* 62:578–592 | 10.1016/j.neuron.2009.03.028 | M4 | ISN in cat V1; surround suppression benchmark (Q3) |
| ✓ | Sanzeni A, Akitake B, Goldbach HC, Leedy CE, Brunel N, Histed MH (2020) Inhibition stabilization is a widespread property of cortical networks. *eLife* 9:e54875 | 10.7554/eLife.54875 | – | ISN present even at spontaneous activity in mouse; whole-I ISN test design |
| ✓ | Murphy BK, Miller KD (2009) Balanced amplification: a new mechanism of selective amplification of neural activity patterns. *Neuron* 61:635–648 | 10.1016/j.neuron.2009.02.005 | – | Non-normal amplification in E–I nets: a route to modular activity without det → 0 (Q1) |

## B. Foundations: perturbation and influence theory
| | Reference | DOI | Ref | What it constrains here |
|---|---|---|---|---|
| ✓ | Sadeh S, Clopath C (2020) Theory of neuronal perturbome in cortical networks. *PNAS* 117:26966–26976 | 10.1073/pnas.2004568117 | M13, S9 | Linear-response influence; feature-specific suppression from strong E–I loops |
| ✓ | Sadeh S, Clopath C (2020) Patterned perturbation of inhibition can reveal the dynamical structure of neural processing. *eLife* 9:e52757 | 10.7554/eLife.52757 | M68 | I-stim as a probe of regime; Q2 patterned I perturbations |
| ✓ | Chau HY, Miller KD, Palmigiano A (2025) Exact linear theory of perturbation response in a space- and feature-dependent cortical circuit model. *PNAS* 122:e2426758122 | 10.1073/pnas.2426758122 | M14 | Closest existing theory to our 2D space × feature model; check overlap before S4 |
| ✓ | Cai B et al. (2020) Modeling robust and efficient coding in the mouse primary visual cortex using computational perturbations. *bioRxiv* | 10.1101/2020.04.21.051268 | M12 | Model-based perturbation analysis in mouse V1 |
| ✓ | Chettih SN, Harvey CD (2019) Single-neuron perturbations reveal feature-specific competition in V1. *Nature* 567:334–340 | 10.1038/s41586-019-0997-6 | M6 | Mouse single-cell influence: net suppression, like-to-like competition |
| ✓ | Oldenburg IA, Hendricks WD, Handy G, et al. (2024) The logic of recurrent circuits in the primary visual cortex. *Nat Neurosci* 27:137–147 | 10.1038/s41593-023-01510-5 | M7, S10 | Ensemble holographic stimulation (Q2); suppression in mouse V1 |
| ✓ | Trousdale J, Hu Y, Shea-Brown E, Josić K (2012) Impact of network structure and cellular response on spike time correlations. *PLoS Comput Biol* 8:e1002408 | 10.1371/journal.pcbi.1002408 | – | Linear response of spiking nets; maps rate gains to spiking (Phase 4) |
| ✓ | Ocker GK, Josić K, Shea-Brown E, Buice MA (2017) Linking structure and activity in nonlinear spiking networks. *PLoS Comput Biol* 13:e1005583 | 10.1371/journal.pcbi.1005583 | – | Beyond-linear corrections for spiking gain measurements |

## C. Ferret E–I circuit constraints (Fitzpatrick/Scholl)
| | Reference | DOI | Ref | What it constrains here |
|---|---|---|---|---|
| ✓ | Wilson DE, Smith GB, Jacob A, Walker T, Dimidschstein J, Fishell GJ, Fitzpatrick D (2017) GABAergic neurons in ferret visual cortex participate in functionally specific networks. *Neuron* 93:1058–1065.e4 | 10.1016/j.neuron.2017.02.035 | M15 | I cells less selective (1−CV: GAD+ 0.46, SOM+ 0.34, PV+ 0.48, Exc 0.52); κ range for I |
| ✓ | Wilson DE, Scholl B, Fitzpatrick D (2018) Differential tuning of excitation and inhibition shapes direction selectivity in ferret visual cortex. *Nature* 560:97–101 | 10.1038/s41586-018-0354-1 | M62, S4 | Broader/offset I tuning; evidence for spatially extended I |
| ✓ | Scholl B, Wilson DE, Jaepel J, Fitzpatrick D (2019) Functional logic of layer 2/3 inhibitory connectivity in ferret visual cortex. *Neuron* 104:451–457.e3 | 10.1016/j.neuron.2019.08.004 | M63 | GABAergic boutons not co-tuned with local map; I→E draws from co- and differently tuned domains: low κEI |

## D. Q1 theory: pattern formation, LELI, spatial balanced networks
| | Reference | DOI | Ref | What it constrains here |
|---|---|---|---|---|
| ✓ | Turing AM (1952) The chemical basis of morphogenesis. *Phil Trans R Soc B* 237:37–72 | 10.1098/rstb.1952.0012 | M45 (cited there as a 2004 reprint) | Origin of finite-wavelength instability |
| ✓ | von der Malsburg C (1973) Self-organization of orientation sensitive cells in the striate cortex. *Kybernetik* 14:85–100 | 10.1007/BF00288907 | M17 | LELI map self-organization |
| ✓ | Ermentrout GB, Cowan JD (1979) A mathematical theory of visual hallucination patterns. *Biol Cybern* 34:137–150 | 10.1007/BF00336965 | M19 | Wilson–Cowan pattern formation; static vs oscillatory instability |
| ✓ | Pinto DJ, Ermentrout GB (2001) Spatially structured activity in synaptically coupled neuronal networks: II. Lateral inhibition and standing pulses. *SIAM J Appl Math* 62:226–243 | 10.1137/S0036139900346465 | S5 | E–I lateral inhibition; standing pulses (SI title is truncated; pages match Part II, not Part I 62:206–225) |
| ✓ | Kang K, Shelley M, Sompolinsky H (2003) Mexican hats and pinwheels in visual cortex. *PNAS* 100:2848–2853 | 10.1073/pnas.0138051100 | M18 | Effective LELI from E–I nets without anatomical Mexican hat; key for "CD yet modular" |
| ✓ | Rosenbaum R, Doiron B (2014) Balanced networks of spiking neurons with spatially dependent recurrent connections. *Phys Rev X* 4:021039 | 10.1103/PhysRevX.4.021039 | – | Balanced state requires spatial conditions on σ; k > 0 instability |
| ✓ | Rosenbaum R, Smith MA, Kohn A, Rubin JE, Doiron B (2017) The spatial structure of correlated neuronal variability. *Nat Neurosci* 20:107–114 | 10.1038/nn.4433 | M40 | Correlation vs distance from E–I widths; noise-correlation proxy (Phase 1) |
| ✓ | Huang C, Ruff DA, Pyle R, Rosenbaum R, Cohen MR, Doiron B (2019) Circuit models of low-dimensional shared variability in cortical networks. *Neuron* 101:337–348.e4 | 10.1016/j.neuron.2018.11.034 | – | σI > σE loses stability first at k ≠ 0; slow inhibition → instability; τI/τE as a Q1 parameter |
| ✓ | Kaschube M, Schnabel M, Löwel S, Coppola DM, White LE, Wolf F (2010) Universality in the evolution of orientation columns in the visual cortex. *Science* 330:1113–1116 | 10.1126/science.1194869 | – | Pinwheel density per Λ²: ferret 3.15 [3.08, 3.22]; map statistics check (Phase 2) |
| – | Christie IK, Miller P, Van Hooser SD (2017) Cortical amplification models of experience-dependent development of selective columns and response sparsification. *J Neurophysiol* 118:874–893 | DOI not verified (PMC5539461, PMID 28515285) | M23 | Amplification models of columns |

## E. Ferret modular activity and development (Smith/Kaschube/Fitzpatrick)
| | Reference | DOI | Ref | What it constrains here |
|---|---|---|---|---|
| ✓ | Smith GB, Hein B, Whitney DE, Fitzpatrick D, Kaschube M (2018) Distributed network interactions and their emergence in developing neocortex. *Nat Neurosci* 21:1600–1608 | 10.1038/s41593-018-0247-5 | M20, S7 | Modular spontaneous activity, correlations significant beyond 2 mm; heterogeneous LE/LI model (Λ ≡ 1 mm) |
| ✓ | Mulholland HN, Hein B, Kaschube M, Smith GB (2021) Tightly coupled inhibitory and excitatory functional networks in the developing primary visual cortex. *eLife* 10:e72456 | 10.7554/eLife.72456 | – | I activity is modular and co-aligned with E at the same wavelength (E 0.81, I 0.84 mm) |
| ✓ | Mulholland HN, Kaschube M, Smith GB (2024) Self-organization of modular activity in immature cortical networks. *Nat Commun* 15:4145 | 10.1038/s41467-024-48341-x | M21, S6 | Uniform optogenetic drive evokes modular activity (Λ 0.82 mm): recurrent, not inherited; LE/LI with heterogeneity |
| ✓ | Powell NJ, Hein B, Kong D, Elpelt J, Mulholland HN, Kaschube M, Smith GB (2024) Common modular architecture across diverse cortical areas in early development. *PNAS* 121:e2313743121 | 10.1073/pnas.2313743121 | – | Wavelength 0.83–0.92 across areas (V1 0.86); correlation at 2 mm |
| ✓ | Powell NJ, Hein B, Kong D, Elpelt J, Mulholland HN, Holland, Kaschube M, Smith GB (2025) Developmental maturation of millimeter-scale functional networks across brain areas. *Cereb Cortex* 35:bhaf007 | 10.1093/cercor/bhaf007 | M69 | Wavelength falls slightly with age; V1 long-range correlation stays or rises after eye opening |
| ✓ | Lempel AA, Trägenap S, Tepohl C, Kaschube M, Fitzpatrick D (2025) Development of coherent cortical responses reflects increased discriminability of feedforward inputs and their alignment with recurrent circuits. *Neuron* 113:3834–3845.e8 | 10.1016/j.neuron.2025.08.014 | M22, S8 | Alignment of feedforward and recurrent modular structure over development |

## F. Anatomy used in S3 / Q3 (verified so far)
| | Reference | DOI | Ref | What it constrains here |
|---|---|---|---|---|
| ✓ | Bosking WH, Zhang Y, Schofield B, Fitzpatrick D (1997) Orientation selectivity and the arrangement of horizontal connections in tree shrew striate cortex. *J Neurosci* 17:2112–2127 | 10.1523/JNEUROSCI.17-06-02112.1997 | M71 | Long-range extent, iso-orientation bias beyond ~500 µm, axial anisotropy |
| ✓ | Durack JC, Katz LC (1996) Development of horizontal projections in layer 2/3 of ferret visual cortex. *Cereb Cortex* 6:178–183 | 10.1093/cercor/6.2.178 | – | Ferret timeline: clusters by ~P34, adult-like ~P45 |
| ✓ | Ruthazer ES, Stryker MP (1996) The role of activity in the development of long-range horizontal connections in area 17 of the ferret. *J Neurosci* 16:7253–7269 | 10.1523/JNEUROSCI.16-22-07253.1996 | – | Patchy projections over several mm; no patchiness at P21, clustering by P27 |
| ✓ | Weliky M, Katz LC (1994) Functional mapping of horizontal connections in developing ferret visual cortex: experiments and modeling. *J Neurosci* 14:7291–7305 | 10.1523/JNEUROSCI.14-12-07291.1994 | – | Clustered horizontal connections link iso-orientation columns at eye opening |
| ✓ | Chavane F, Perrinet LU, Rankin J (2022) Revisiting horizontal connectivity rules in V1: from like-to-like towards like-to-all. *Brain Struct Funct* 227:1279–1295 | 10.1007/s00429-022-02455-4 | M72 | Against strict like-to-like long-range rules; sets κ range for the long-range kernel |

## Not yet verified (from the plan's reading list or the paper; verify before citing)
Q2: Marshel et al. 2019; Carrillo-Reid et al. 2019; Russell et al. 2024 (M11).
Q3 and anatomy: Gilbert & Wiesel 1989; McGuire et al. 1991; Polat et al. 1998; Sceniak et al. 1999; Schwabe et al. 2006; Weliky et al. 1995 (M59); Kisvárday et al. 1993/1994 (M53–55); Buzás et al. 2001 (M56); Stepanyants et al. 2008/2009 (M57–58); Roerig & Chen 2002 (M60); Chen et al. 2005 (M61).
Adult ferret map spacing: Chapman, Stryker & Bonhoeffer 1996 (*J Neurosci* 16:6443) and Rao, Toth & Sur 1997 are candidates; full text not read yet.
