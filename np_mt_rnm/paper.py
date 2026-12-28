"""Manuscript metadata, verbatim from the manuscript sources.

Source: NP_MT1.tex and NP_MT_SUP1.tex (manuscript version of 2026-11-26).
Text is copied word for word; only LaTeX markup is translated (``\\%`` -> ``%``,
``$\\Delta_i$`` -> ``Δ<sub>i</sub>``, ``\\kappa`` -> ``κ``). Used for the SBML model
notes, the webapp and the README so that all of them carry the manuscript's own
words. If the manuscript text changes, update this file.
"""
from __future__ import annotations

TITLE = (
    "Regulatory network modelling of mechanotransduction and molecular "
    "interventions in nucleus pulposus cells"
)

AUTHORS: tuple[str, ...] = (
    "Zerihun G. Workineh",
    "Francis Kiptengwer Chemorion",
    "Jérôme Noailly",
)
CORRESPONDING_AUTHOR = "Zerihun G. Workineh"
CORRESPONDING_EMAIL = "zerihungetahun.workineh@upf.edu"

AFFILIATION = (
    "Barcelona Centre for New Medical Technologies (BCN MedTech), Department of "
    "Engineering, Universitat Pompeu Fabra, Barcelona, 08018, Spain"
)

KEYWORDS: tuple[str, ...] = (
    "Nucleus pulposus",
    "Intervertebral disc",
    "Mechanotransduction",
    "Regulatory network modeling",
    "Mechanical loading",
    "Intervertebral disc degeneration",
    "Systems biology",
)

ABSTRACT = (
    'Intervertebral disc degeneration, a major contributor to chronic low back pain, is '
    'influenced by mechanical loading-dependent regulation of nucleus pulposus (NP) cell '
    'phenotype. Although individual mechanotransduction pathways have been characterised, '
    'how their regulatory interactions integrate mechanical cues into coordinated cellular '
    'responses remains incompletely understood. Here, we present an NP-specific, signed, '
    'directed regulatory network model (RNM) comprising 146 nodes and 353 literature- '
    'supported interactions. Topological analysis revealed sparse connectivity and short '
    'directed paths. Using the SQUADS semi-quantitative formalism, we simulated steady- '
    'state responses to hypo-loading (Hypo), normal loading (NL), and hyper-loading (HL). '
    'NL maintained high ACAN, COL2A1, SOX9, and TIMP3 activity alongside survival and '
    'antioxidant signalling. HL promoted inflammatory and catabolic regulation, with '
    'increased NF-κB, MMP13, ROS, and CASP3 activity. Hypo reduced anabolic activity while '
    'retaining sustained calcium, ROS, AMPK, and apoptotic signalling. Independent '
    'falsification against 39 literature-derived NL–HL directional benchmarks yielded 37 '
    'concordant predictions (94.9%), with contradictory HSF1 and CCN2 predictions. We '
    'screened 48 single- and dual-node interventions under sustained HL, quantifying rescue '
    'as percentage reductions in Euclidean module-profile distance to NL. SOX9 activation '
    'achieved 82.8% extracellular matrix profile recovery and 85.9% with ROS suppression. '
    'SOX9 activation with NF-κB suppression achieved 57.0% inflammatory/proteolytic-module '
    'and 66.0% growth-factor-module recovery. FOXO activation with ROS suppression achieved '
    '68.9% oxidative-stress/proteostasis-module recovery, while NRF2 activation with PIEZO1 '
    'suppression achieved 37.5% cell-survival-module recovery. The RNM provides a '
    'mechanistic framework for computational prioritization of candidate therapeutic '
    'targets and intervention combinations. Its predictions can guide subsequent '
    'preclinical validation in NP-cell and disc-explant models under controlled mechanical '
    'loading. Experimental validation, incorporation of time-dependent loading, and '
    'calibration of regulatory parameters are necessary to establish the therapeutic '
    'relevance of these predictions and improve the model\'s translational applicability.'
)

# Figure number and caption (HTML) for every computational figure, keyed by the
# manuscript's file name. Main-text figures 1-9 (Figures 1, 8 and 9 are
# schematics); supplementary figures S1-S3 in NP_MT_SUP1.tex order (S1 is the
# curation-workflow schematic).
_RESCUE_SET1 = (
    "Top 20 node-clamping strategies ranked by HL-to-NL profile recovery in four "
    "modules: (A) ECM anabolism and phenotype markers, (B) growth factors, (C) "
    "transcription factors, and (D) cytokines, chemokines, proteases, and related "
    "mediators. Each percentage is the reduction in the module-specific Euclidean "
    "distance to the NL reference relative to the unperturbed HL-to-NL distance."
)
_RESCUE_SET2 = (
    "Top 20 node-clamping strategies ranked by HL-to-NL profile recovery in four "
    "modules: (A) metabolic and related nodes, (B) ion channels and related nodes, "
    "(C) oxidative-stress defense and proteostasis, and (D) cell survival, "
    "apoptosis, mitophagy, and DNA-damage responses. Recovery percentages are "
    "defined relative to the original module-specific HL-to-NL Euclidean distance."
)
_FALS = (
    "RNM falsification results for 39 experimental benchmarks. (A) Mean "
    "steady-state node activation under NL and HL, with standard deviations (SD) "
    "across 100 replicate simulations per condition. (B) Directional comparison of "
    "RNM predictions and literature-derived responses. (C) Forest plot of "
    "RNM-calculated loading effects (Δ<sub>i</sub>=x̄<sub>i</sub><sup>NL</sup>−"
    "x̄<sub>i</sub><sup>HL</sup>) with 95% bootstrap confidence intervals (CIs)."
)
_NODE_RESOLVED_TAIL = (
    " Blue circles and orange squares identify the first- and second-ranked "
    "interventions within each module, respectively. Points indicate mean paired "
    "intervention-minus-HL activation changes; horizontal error bars show SD across "
    "100 matched simulations."
)
FIGURES: dict[str, tuple[str, str]] = {
    "TOPO_STATS": (
        "Figure 2",
        ("Topological metrics of the NP mechanotransduction network. (A) nodes ranked "
        "by signed out-degree, including the number of inhibitory (red) and "
        "activating (blue) outgoing edges, (B) nodes ranked by betweenness "
        "centrality, and (C) nodes ranked by harmonic closeness centrality."),
    ),
    "BSL_ECM_GF": (
        "Figure 3",
        ("Baseline mean activation under Hypo (blue), NL (green), and HL (red). Bars "
        "represent means across 100 replicate simulations per condition; error bars "
        "indicate ±1 SD. (A) Extracellular-matrix and phenotype markers; (B) growth "
        "factors; (C) transcription factors; and (D) cytokines, chemokines, "
        "proteases, and related mediators. Activations are bounded between 0 and 1; "
        "symmetric SD whiskers can extend beyond these bounds."),
    ),
    "BSL_MET_OXI": (
        "Figure 4",
        ("Baseline mean activation under Hypo (blue), NL (green), and HL (red). Bars "
        "represent means across 100 replicate simulations per condition; error bars "
        "indicate ±1 SD. (A) Metabolic and related signaling nodes; (B) ion channels "
        "and calcium-associated nodes; (C) oxidative-stress defense and "
        "proteostasis; and (D) cell survival, apoptosis, and mitochondrial-stress "
        "markers. Activations are bounded between 0 and 1; symmetric SD whiskers can "
        "extend beyond these bounds."),
    ),
    "NP_MT_FALS_RECT": ("Figure 5", _FALS),
    "NP_MT_FALS": ("Figure 5", _FALS),
    "Top20_ECM_TrueRescue": ("Figure 6", _RESCUE_SET1),
    "Top20_GF_TrueRescue": ("Figure 6", _RESCUE_SET1),
    "Top20_TF_TrueRescue": ("Figure 6", _RESCUE_SET1),
    "Top20_CYT_TrueRescue": ("Figure 6", _RESCUE_SET1),
    "Top20_MET_TrueRescue": ("Figure 7", _RESCUE_SET2),
    "Top20_ION_TrueRescue": ("Figure 7", _RESCUE_SET2),
    "Top20_OXI_TrueRescue": ("Figure 7", _RESCUE_SET2),
    "Top20_CS_TrueRescue": ("Figure 7", _RESCUE_SET2),
    "NodeResolved_ECM_GF_TF_CYT": (
        "Figure S2",
        "Node-resolved responses for the two highest-ranked interventions in four "
        "functional modules: (A) ECM anabolism and phenotype markers, (B) growth "
        "factors, (C) transcription factors, and (D) cytokines, chemokines, "
        "proteases, and others." + _NODE_RESOLVED_TAIL,
    ),
    "NodeResolved_MET_ION_SURV_OXI": (
        "Figure S3",
        "Node-resolved responses for the two highest-ranked interventions in four "
        "functional modules: (A) metabolic and related regulators, (B) ion channels "
        "and related processes, (C) cell survival, apoptosis, mitophagy, and DNA "
        "damage, and (D) oxidative-stress defense and proteostasis."
        + _NODE_RESOLVED_TAIL,
    ),
}

# Supplementary Results, "Node-resolved intervention responses".
NODE_RESOLVED_INTRO = (
    "Figs. S2 and S3 show node-level responses for eight selected modules. Within "
    "each module, the two interventions with the highest module-level rescue "
    "scores were selected from the 48 screened strategies. Points show mean "
    "steady-state activation differences between each intervention and its paired "
    "HL replicate; error bars show the standard deviation of these differences "
    "across 100 simulations."
)

# Results, "Model falsification using independent NP mechanobiology experiments".
FALSIFICATION_SUMMARY = (
    "Of the 39 experimental benchmarks, 37 (94.9%) showed RNM-predicted effects "
    "concordant with their literature-derived directionality. Agreement was "
    "observed for all six benchmarks with positive literature-derived "
    "directionality (\"+\"; 6/6, 100%) and for 31 of the 33 benchmarks with "
    "negative directionality (\"−\"; 31/33, 93.9%). The remaining two benchmarks, "
    "HSF1 and CCN2, were contradictory (5.1%), and none was indeterminate."
)

# Results, "Hyper-to-Normal rescue screening via node clamping" (first paragraph).
RESCUE_SUMMARY = (
    "The 48 single- and dual-node clamping strategies produced different degrees "
    "of HL-to-NL profile recovery across the eight functional modules. The highest "
    "module-specific scores ranged from 10.4% for ion channels and related nodes "
    "to 85.9% for ECM anabolism and phenotype markers. Here, recovery denotes the "
    "percentage reduction in the Euclidean distance from the intervention profile "
    "to the NL reference, normalized to the original HL-to-NL distance within each "
    "module."
)
