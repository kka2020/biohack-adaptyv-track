# Adaptyv Biosecurity Track: Hantaan Gc Binder Design

## Working brief for a fresh session

This document describes a defensive, entirely computational protein-design
project for a public competition organised by Adaptyv Bio with Imperial College
London. The goal is to design a new protein that binds a purified viral surface
protein. No live virus or viral engineering is involved.

The scientific recommendations below use Guardado-Calvo et al., *PLoS
Pathogens* 2016 (PMID 27783711), the conformational reinterpretation by Serris
et al. 2020 (PMID 32937107), and newer clarification from the track organiser.
Where the original PDF and these updates differ, the organiser's updates take
precedence. Literature and non-trivial technical claims were audited through
Amass and authoritative primary sources on 2026-11-29. Inline links identify
the evidence for each major claim. Preprints are labelled as such; assay rules
and organiser clarifications are identified separately from peer-reviewed
findings. Recommendations are design choices, not experimentally established
facts. The note about AI assistants was checked against public Anthropic
documentation on 2026-11-28.

### Recommended strategy in one paragraph

Use the **Gc monomer in 5LJY** as the closer available structural model for the
assay, while treating the assay conformation as unknown. 5LJY is an extended
intermediate, not genuine pre-fusion Gc. Prioritise the **3D8 epitope** after
confirming that its local geometry and exposure are robust across both 5LJY and
5LJZ. Keep **A5/3G1** as a secondary option because its binding geometry is
experimentally observed but its local region is partly disordered. Generate
small, cysteine-free miniproteins, then filter them for foldability, interface
confidence, conformational robustness, expression-related properties, binder-tag
compatibility, novelty, and diversity.

### Intended reader

The reader has a strong computing or machine-learning background but little
biochemistry experience. Explain biological terms when they first appear. Do
not assume familiarity with structural-biology vocabulary or PDB conventions.

### Why this target matters

The original track brief provides public-health motivation, which was checked
against current WHO sources:

- Hantaviruses are carried by rodents. People usually become infected through
  contact with infected rodents or their urine, droppings, or saliva. WHO
  estimates 10,000 to more than 100,000 infections annually, with the largest
  burden in Asia and Europe. There is no specific curative treatment; early
  supportive care improves survival. Human-to-human transmission in Europe and
  Asia has not been documented, while limited transmission is documented for
  Andes virus in the Americas
  ([WHO fact sheet, 2026](https://www.who.int/news-room/fact-sheets/detail/hantavirus)).
- Hantaan virus circulates in Asia and causes haemorrhagic fever with renal
  syndrome, which primarily damages the kidneys and blood vessels. WHO reports
  case-fatality rates of **<1–15% across hantaviruses in Asia and Europe**, not
  a single Hantaan-specific rate
  ([WHO fact sheet](https://www.who.int/news-room/fact-sheets/detail/hantavirus)).
- WHO's 2024 prioritisation framework rates **Hantaviridae as a high-risk
  family** and lists *Orthohantavirus hantanense* among selected priority
  pathogens in relevant regions
  ([WHO framework and tables](https://www.who.int/publications/m/item/pathogens-prioritization-a-scientific-framework-for-epidemic-and-pandemic-research-preparedness)).
- The track brief also describes the 2026 Andes-virus outbreak aboard the MV
  Hondius. WHO reported 13 cases and 3 deaths, with contacts followed in 33
  countries and territories, and confirmed containment on 2 July 2026
  ([WHO Disease Outbreak News](https://www.who.int/emergencies/disease-outbreak-news/item/2026-DON611)).

This background explains the defensive purpose of the track. It does not imply
that a Gc-binding design is already a treatment.

---

## 1. Project deliverable and judging

The **main hackathon deliverable is the demo video and pitch**. The task also
requires ranked candidate sequences designed entirely in silico. The leading
teams have their designs synthesised and tested by Adaptyv. Results are expected
approximately three weeks after the hackathon and are published openly on
Proteinbase.

Teams may continue designing after the hackathon and submit sequences later.
Winning teams receive access to Adaptyv's Foundry platform to submit sequences
and experiments directly. Confirm the exact post-hackathon deadline and portal
workflow with the organiser.

### Submission format

Submit one CSV with two columns:

```csv
name,sequence
candidate_001,MKTY...
candidate_002,MKAY...
```

Each team may submit **at most 50 sequences**, accompanied by **a short note on
the tools used**. Each design must:

- Contain one protein chain.
- Contain at most 250 amino acids.
- Use only the 20 standard amino acids.
- Be submitted as a bare binder sequence without expression or purification tags.
- Be ranked best-first according to your own assessment.

Any reasonable binder format is allowed: a miniprotein, peptide, nanobody
(VHH), or single-chain variable fragment (scFv, submitted as one chain with its
linker). Our current design strategy favours small de novo miniproteins for
simplicity, but Adaptyv explicitly supports VHHs and scFvs too; Section 7 gives
the evidence and trade-offs.

Only the top designs in your own ranking are tested. The ranking is therefore
part of the deliverable, not an afterthought.

### Judging criteria

| Criterion | What a strong submission shows |
|---|---|
| Rationale | Why this target conformation, epitope, and binder format were chosen |
| In silico evidence | Predicted complexes, justified confidence metrics, independent checks, and filtering |
| Novelty | A reported sequence- or structure-level novelty metric and a clear account of the design method |
| Pitch | A clear explanation that honestly states limitations and possible failure modes |

Targeting a previously bound epitope is acceptable and does not require an
epitope-novelty metric. A design with no meaningful sequence identity to a
published antibody can be novel even when it targets the same epitope.
Scaffolding a known binding interface is allowed; pure de novo design is
preferred as more interesting. State which approach was used.

Judging is based on these criteria, not on the later laboratory results.
Prizes are first place: 50 tested designs and $1,000; second: 30 tested
designs; third: 20 tested designs.

---

## 2. Essential biology and vocabulary

A **protein** is a chain of amino acids. An amino acid within that chain is
called a **residue**. The chain folds into a three-dimensional structure, and
that structure determines which other molecules it can bind.

A **residue number** identifies a position in the chain. For example, `R893`
means arginine at position 893 in the specified numbering system. A PDB
structure additionally gives three-dimensional coordinates for the atoms in
each residue.

Other terms used throughout this brief:

| Term | Meaning in this project |
|---|---|
| Target | The purified Gc protein to which we want to bind |
| Binder | The new protein sequence we are designing |
| Epitope | The patch of target residues contacted by a binder |
| Paratope | The patch of binder residues that contacts the target |
| Binding interface | Both sides of the contact surface: epitope plus paratope |
| Ectodomain | The portion of a membrane protein outside the membrane; this is the soluble assay construct |
| Affinity | Binding strength, often reported as `K_D`; lower `K_D` means tighter binding |
| Pre-fusion | Gc's structure before it drives membrane fusion |
| Post-fusion | Gc's rearranged structure after membrane fusion |
| Hotspots | Selected target residues given to a generative model as residues the designed binder should contact |

An epitope is not necessarily a consecutive sequence segment. Protein folding
can bring residues from different sequence positions together on one surface.
Gc is not an enzyme, so its binding sites should not be called "active sites."

### What Gc does

Hantaan virus uses two surface glycoproteins:

1. **Gn** helps the virus attach to a host cell and shields Gc on the virion.
2. The cell internalises the virus into an endosome, which becomes acidic.
3. Acid triggers **Gc** to extend and insert into the host membrane. Hantavirus
   Gc uses residues from **three membrane-insertion loops**, not one fusion
   loop.
4. Gc folds back into a hairpin, pulling the viral and host membranes together
   until they merge.

The class-II fusion mechanism, three membrane-insertion loops, and domain
rearrangements are established by Guardado-Calvo et al.; the Gn/Gc lattice and
fusion-control mechanism are described by Serris et al.
([PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/);
[PMID 32937107](https://pubmed.ncbi.nlm.nih.gov/32937107/)).

Pre-fusion Gc can be pictured as a loaded spring; post-fusion Gc is the
rearranged state after the spring has fired. Gc interacts with the host
**membrane**, not with a host protein receptor.

### Gc architecture

Gc contains three beta-sheet-rich domains, called domains I, II, and III, plus
an N-terminal tail. Domain II carries the membrane-interacting tip. During
fusion, the domains mostly retain their internal folds but move relative to one
another. Domain III moves especially dramatically and swaps packing partners in
the post-fusion trimer, including contacts with an adjacent subunit
([PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/)).

This leads to a useful **design heuristic**, rather than an absolute rule:

- A site within one domain and one chain is more likely to preserve its local
  geometry across conformational states.
- A site spanning a domain junction or two chains may be created or destroyed
  by rearrangement.

This is a structural heuristic, not an absolute guarantee. In particular, a
site involving two chains in the post-fusion trimer does not exist in the
monomeric assay protein.

---

## 3. Define the exact target

### 3.1 UniProt is the precursor, not just the assay construct

UniProt entry
[`P08668`](https://www.uniprot.org/uniprotkb/P08668) is a reviewed
**1,135-residue envelopment polyprotein**, also called the glycoprotein
precursor. A host signal peptidase cleaves it between residues 648 and 649 to
produce Gn and Gc.

```text
P08668: complete envelopment polyprotein, residues 1–1135
├── Signal peptide, 1–18
├── Gn, 19–648
└── Gc, 649–1135
    ├── Gc ectodomain, 649–1105  ← assay target
    ├── Transmembrane helix, 1106–1126
    └── Cytoplasmic tail, 1127–1135
```

The assay construct is therefore only the **457-residue Gc ectodomain**, not
the whole UniProt entry and not even the full-length Gc protein.

| Item | Value |
|---|---|
| Reference sequence | UniProt `P08668`, Hantaan virus strain 76–118 |
| Assay target | Gc ectodomain, UniProt/polyprotein residues 649–1105 |
| Assay protein | Acro `PRN-V52H4`, C-terminal His-tag, approximately 52.5 kDa |
| Target expression | HEK293 cells |
| Measurement conditions | Soluble Gc flowed in solution at pH 7.4 |
| Target length | 457 residues |

### 3.2 Choose a working model without assuming the assay conformation

| Structure | What it contains | How to use it |
|---|---|---|
| `5LJY` | 3.0 Å, neutral-pH Gc monomer bound to scFv A5; reinterpreted as an **extended intermediate** with domain III displaced | Primary generation model |
| `5LJZ` | 1.6 Å, acidic-pH **post-fusion trimer**, with W115H mutation | Local epitope comparison and conformational-robustness check |

The original track PDF incorrectly describes both structures as post-fusion.
Guardado-Calvo et al. originally described 5LJY as pre-fusion, but Serris et al.
2020 showed that genuine pre-fusion organisation requires Gn and the Gc stem.
Those elements are absent from 5LJY, and domain III is displaced. **Neither
supplied structure is genuine pre-fusion Gc.** Guardado-Calvo et al. reported
the original structures and the 5LJZ W115H mutation; Serris et al. explicitly
describe the earlier monomer as an antibody-stabilised extended conformation
with a displaced domain III after stem proteolysis
([PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/);
[PMID 32937107](https://pubmed.ncbi.nlm.nih.gov/32937107/)).

The assay uses the Gc ectodomain alone, residues 649–1105, expressed in HEK293
cells and measured in solution at pH 7.4. Adaptyv reports a clean HPLC-SEC
readout. Together with the structural paper's SEC/MALS finding that its soluble
ectodomain was monomeric at neutral and acidic pH, this supports an expectation
that the assay protein is monomeric
([PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/); assay details:
organiser clarification).

HPLC-SEC reports effective size and sample behaviour, not the arrangement of
individual domains. Adaptyv has **not experimentally characterised the assay
protein's conformation**, so it remains open. A monomer can adopt multiple
conformations.

Use 5LJY because it is the closer available monomeric, neutral-pH model, not
because it is proven to match the assay. Prefer domain-local epitopes whose
geometry and exposure are present in both 5LJY and 5LJZ. State the targeted
epitopes and this remaining uncertainty explicitly in the pitch.

Download the structures with:

```bash
curl -O https://files.rcsb.org/download/5LJY.pdb
curl -O https://files.rcsb.org/download/5LJZ.pdb
```

### 3.3 Align the actual PDB chain before using residue numbers

Literature commonly numbers Gc from its own first residue. UniProt numbers the
complete precursor. For this entry:

```text
UniProt/polyprotein residue = Gc residue + 648
Gc residue                  = UniProt/polyprotein residue - 648
```

Examples:

```text
Gc residue 1   = UniProt residue 649
Gc residue 280 = UniProt residue 928
Gc residue 457 = UniProt residue 1105
```

The PDB author numbering may follow either system or contain construct-specific
gaps. Align the actual PDB chain sequence to the reference sequence instead of
assuming the offset. Check both the intended construct sequence (`SEQRES`) and
the residues with modelled coordinates; unresolved loops can create differences.

This mapping step produces a table of:

```text
PDB chain/residue identifier ↔ Gc number ↔ UniProt number
```

Use verified PDB identifiers in all structural scripts and hotspot files.

---

## 4. Select epitopes before generating binders

Epitope selection answers **where the binder should attach**. It does not yet
estimate a candidate binder's affinity. The output is a prioritised site list,
a target coordinate file, and verified hotspot residue identifiers.

### 4.1 Start with experimentally supported candidates

| Candidate | Evidence | Structural assessment | Recommendation |
|---|---|---|---|
| **3D8 region** | Neutralising monoclonal antibody; peptide-mapped epitope ([PMID 22933664](https://pubmed.ncbi.nlm.nih.gov/22933664/)) | Ordered i strand in domain II, opposite the disordered tip ([PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/)) | **Primary candidate, subject to two-structure validation** |
| **A5/3G1 region** | A5 complex is structurally resolved; neutralising 3G1 largely overlaps it ([PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/)) | Domain-II bc loop around Gc 96–105; partly disordered at neutral pH | **Secondary site** |
| **Domain-II k strand** | Puumala escape mutation S287F against neutralising antibody 1C9 ([PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/)) | Cross-species and indirect evidence; later structural mapping is more complex | Optional exploratory site |
| **Domain I/II trimer core** | Domain-III and stem peptides inhibit hantavirus fusion and entry ([PMID 27414047](https://pubmed.ncbi.nlm.nih.gov/27414047/)) | Depends on transitional or post-fusion geometry; not established in the assay monomer | Reject for this assay |

The A5 antibody is a crystallisation chaperone obtained from a hantavirus-naive
human scFv library, not a reported neutralising antibody. It is close to
germline and binds Gc with micromolar affinity in the structural paper. Its
complex is nevertheless valuable because it provides experimentally observed
binding geometry and a positive control. The reported 3G1 epitope maps to the
bc loop at Gc 96–105 and largely overlaps A5; `YPWHTAKCHY` is the corresponding
Hantaan sequence motif
([PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/)).

The 1C9 observation should remain low-confidence design evidence. The Hantaan
structural paper maps the Puumala S287F escape mutation to the domain-II k
strand, while the Puumala post-fusion paper describes the broader 1C9 epitope
as domain-I-associated and conformation-dependent
([PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/);
[PMID 27783673](https://pubmed.ncbi.nlm.nih.gov/27783673/)).

For each leading site, align the corresponding local region in 5LJY and 5LJZ.
Compare backbone geometry, side-chain exposure, and dependence on domain III or
another chain. Do not average coordinates or require the whole protein to share
one conformation. The purpose is to find a local surface that remains plausible
across the available models.

### 4.2 Clarify the 3D8 residue ranges

The 3D8 literature and structural review use related but non-identical ranges:

- The 15-residue mapped peptide is polyprotein **882–896**, sequence
  `GFLCPEFPGSFRKKC`. This equals **Gc 234–248**.
- Guardado-Calvo et al. discuss a shorter **Gc 242–248** region, equal to
  polyprotein **890–896**.
- Reported important polyprotein residues include **C885, R893, K894, K895,
  and C896**, corresponding to **Gc 237, 245, 246, 247, and 248**.

The 15-mer and key residues come directly from the 3D8 peptide-scanning and
alanine-scanning study ([PMID 22933664](https://pubmed.ncbi.nlm.nih.gov/22933664/));
the shorter Gc 242–248 i-strand mapping comes from the later structural review
([PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/)). Do not treat the
15-residue peptide, the shorter region, and the exact atomic contact footprint
as interchangeable. There is no supplied 3D8–Gc complex from which to read
every antibody contact. Use the mapped region as experimental evidence and
inspect it in 5LJY before finalising hotspots.

### 4.3 Convert each candidate into a structural patch

The initial method depends on the available evidence.

#### A5: calculate contacts from the existing complex

For each Gc residue, calculate the minimum distance between any of its heavy
atoms and any A5 heavy atom. A practical contact definition is 4.5 Å, with
4–5 Å sensitivity checks.

This produces two lists:

- Gc contact residues: the **A5 epitope**.
- A5 contact residues: the **A5 paratope**.

After extracting this information, remove A5 from the target used to generate a
new binder. A contact count is not an interaction-energy calculation.

#### 3D8 and other sequence-mapped sites: map, then inspect

1. Align the reported peptide or mutation to the verified Gc numbering.
2. Locate those residues in 5LJY.
3. Check whether they form a coherent surface rather than scattered patches.
4. Measure their exposure and inspect their local secondary structure.
5. Define a candidate design patch around exposed functional residues.

For the Puumala-derived k-strand observation, first establish the homologous
Hantaan position through sequence alignment. Do not assume that two viruses use
identical residue numbers.

### 4.4 Apply structural and assay-specific checks

Every viable candidate should pass the following checks.

| Check | What to compute or inspect | Why it matters |
|---|---|---|
| Solvent exposure | Solvent-accessible surface area and side-chain orientation | Buried residues cannot be contacted directly |
| Patch geometry | Three-dimensional positions and available approach directions | A binder needs one accessible, complementary surface |
| Chain and domain | Chain IDs and domain assignments | Avoid interfaces absent from the assay monomer |
| Local order | Missing coordinates, flexible loops, and literature evidence | Flexible epitopes make rigid-body design and confidence scoring less reliable |
| Glycan occlusion | Distance to the glycan at Gc N280 / UniProt N928 | The attached carbohydrate can block nearby surfaces |
| Construct boundaries | Distance from UniProt 649 and the C-terminal His-tag after 1105 | Artificial termini may be disordered or tagged; avoid the C-terminus |
| Gc sensor occlusion | Not applicable: Gc flows in solution and is not immobilised | No Gc face is blocked by the sensor |
| Conformational robustness | Local patch geometry and exposure in both 5LJY and 5LJZ | Reduce dependence on the unknown assay conformation |

Gc has **one** N-linked glycosylation site at **Gc Asn280 / UniProt Asn928**,
on strand j' in domain II. Exclude the region physically occupied by this
glycan. Do not blanket-filter every N-glycosylation sequon. The precise glycan
footprint should be based on a structural model or a stated conservative
approximation, not presented as a universal fixed radius. The single, strictly
conserved Gc N280 glycosylation site is documented in the structural paper
([PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/)). The
HEK293-produced assay target can be glycosylated; binder glycosylation is a
separate expression-system consideration.

The domain-II tip deserves particular caution. At neutral pH it is partly
disordered and is only partly stabilised by A5 in the crystal. A new binder at
the A5/3G1 site may need to pay an energetic cost to order the region.
Structure predictors and interface-confidence metrics can be less reliable for
this type of epitope. This is the main reason to prioritise the ordered 3D8
site.

Optional computational evidence can support, but not replace, these checks:

- **fpocket** identifies small-molecule cavities using Voronoi tessellation and
  alpha spheres ([PMID 19486540](https://pubmed.ncbi.nlm.nih.gov/19486540/)).
  Many protein–protein epitopes are relatively flat, so absence of a deep
  pocket is not grounds for rejection.
- **FTMap** samples small organic probes and identifies interaction hot spots
  from consensus clusters ([PMID 25855957](https://pubmed.ncbi.nlm.nih.gov/25855957/)).
  These are supporting hypotheses, not proof of a protein-binder hotspot.
- **ConSurf** estimates evolutionary rates and conservation from homologous
  sequences and phylogenetic relationships
  ([PMID 27166375](https://pubmed.ncbi.nlm.nih.gov/27166375/)). Conservation
  alone does not establish exposure, affinity, or neutralisation.

### 4.5 Select hotspots

A hotspot list is a small subset of exposed, spatially appropriate epitope
residues supplied to a generator such as RFdiffusion. It need not contain every
residue in the broader patch. Contact frequency alone does not prove that a
residue is an energetic hotspot.

The final site-selection output should contain:

```text
Primary 5LJY target structure and chain
Verified epitope residue list in both structures
Selected hotspot residue identifiers
Local 5LJY/5LJZ geometry and exposure comparison
Excluded or occluded regions
Evidence and rationale for the site
Known uncertainties
```

---

## 5. Generate candidate backbone structures and sequences

The main proposed route is RFdiffusion followed by ProteinMPNN. BindCraft and
BoltzGen are alternative generation routes, not additional mandatory stages.

### Step 1: prepare the generator input

Use the cleaned Gc chain from 5LJY, the verified hotspot identifiers, and any
necessary exclusion constraints. Gc remains fixed. We are designing a new,
separate binder chain, not modifying the target.

### Step 2: generate backbones with RFdiffusion

**Input:** target coordinates and hotspots.  
**Computation:** generate three-dimensional binder backbone geometries
conditioned on the target, consistent with RFdiffusion's backbone-generative
formulation ([PMID 37433327](https://pubmed.ncbi.nlm.nih.gov/37433327/)).  
**Output:** candidate backbone PDB files, generally without a final designed
binder sequence.

The purpose is to propose shapes that can approach and contact the chosen
epitope. These are hypotheses: some may clash, pack poorly, or be impossible to
stabilise with a realistic sequence.

### Step 3: assign sequences with ProteinMPNN

**Input:** each candidate binder backbone.  
**Computation:** inverse folding—choose amino-acid identities likely to
stabilise that backbone while keeping the target sequence fixed in our design
setup ([ProteinMPNN, PMID 36108050](https://pubmed.ncbi.nlm.nih.gov/36108050/)).  
**Output:** one or more candidate sequences per backbone.

ProteinMPNN primarily addresses foldability and local sequence–structure
compatibility. It does not by itself prove binding affinity.

### Alternative generators

- **BindCraft** optimises binder sequences through an AF2-based objective
  ([peer-reviewed method, PMID 40866699](https://pubmed.ncbi.nlm.nih.gov/40866699/)).
  It is computationally demanding; the original track guidance suggests
  approximately 32 GB VRAM minimum and 48 GB recommended. Treat those memory
  figures as track guidance and check the current software configuration.
- **BoltzGen** can generate protein and peptide binders in multiple formats,
  including nanobodies ([preprint, PMID 41394589](https://pubmed.ncbi.nlm.nih.gov/41394589/)).

Do not describe all generators as one sequential pipeline. Choose a route based
on available compute and the desired binder format.

---

## 6. Predict, challenge, and filter the candidates

### 6.1 Check that the binder folds alone

Predict each designed binder's monomer structure using ColabFold/AF2 or an
equivalent method ([ColabFold, PMID 35637307](https://pubmed.ncbi.nlm.nih.gov/35637307/)).
Compare the prediction with the original generated backbone using structural
superposition and self-consistency RMSD.

This asks:

> If a structure predictor sees only the sequence, does it recover the structure
> we intended?

This is a self-consistency check, not automatically independent evidence: a
generator such as BindCraft already uses AF2-derived objectives. Use genuinely
orthogonal checks where possible. Inspect prediction confidence, core packing,
and whether the design depends unrealistically on Gc to adopt its fold.

### 6.2 Predict the target–binder complex

Use Boltz-2 or another justified complex predictor with Gc and the designed
binder. Boltz-2 supports complex-structure prediction, but its published record
is currently a preprint and its affinity claims do not validate this
protein–protein design task ([PMID 40667369](https://pubmed.ncbi.nlm.nih.gov/40667369/)).
Inspect whether:

- The binder contacts the intended epitope and hotspots.
- The binder retains approximately its designed fold.
- The interface is plausible and well packed.
- The binder drifts to another target region.
- There are obvious clashes or poorly resolved interface regions.

Folding well alone is necessary but insufficient: a stable monomer can still be
a non-binder.

### 6.3 Check robustness to conformational uncertainty

At minimum, show that the targeted local surface is structurally consistent
between 5LJY and 5LJZ and that binding does not require domain III or another
chain to occupy a conformation-specific position.

For the strongest candidates, an optional stronger check is to predict the
binder against the corresponding local target region from the alternate
structure. Assess whether the intended binding mode remains plausible. Do not
run this against the full 5LJZ trimer as though it represented the assay
monomer, and do not require every atomic contact to be identical.

### 6.4 Score interface confidence without confusing it for affinity

The proposed primary interface metric is **ipSAE**, which restricts and
rescales PAE-derived interface scoring to reduce whole-chain and non-interface
effects in ipTM. This makes it a reasonable candidate metric for a small binder
against a larger target, but the supporting publications are preprints rather
than settled validation for this assay
([2025 preprint, PMID 39990437](https://pubmed.ncbi.nlm.nih.gov/39990437/);
[2026 extension, PMID 43060432](https://pubmed.ncbi.nlm.nih.gov/43060432/)).
The original track brief points to Adaptyv's **Nipah-competition ipSAE
pipeline** as an existing implementation resource.

ipSAE is a model-confidence signal. It is not a measured `K_D`, a binding
free energy, or proof of binding or neutralisation.

Use additional checks:

- Multiple prediction seeds.
- Consistent interface geometry across predictions.
- Orthogonal structural or sequence-based filters.
- The known **A5–Gc complex as a positive control**.

If the scoring procedure does not treat a crystallographically observed complex
sensibly, investigate the metric and thresholds before trusting its ranking.

### 6.5 Apply developability and tag-compatibility filters

A candidate must be plausible as an expressed and immobilised protein, not just
a high-scoring model output. Filter for:

- Submission length and alphabet compliance.
- Exposed hydrophobic patches and aggregation risk.
- Free cysteines where disulfide-independent designs are intended.
- Extreme charge or predicted pI.
- Low-complexity or repetitive regions.
- Poor core packing or obvious structural defects.
- Likely solubility and expression in a cell-free system.

Adaptyv immobilises the binder, normally through a C-terminal Twin-Strep-tag.
Check whether each finalist's C-terminus points away from Gc and the paratope.
If C-terminal tagging could obstruct binding, select another design, redesign
the terminus, or flag that candidate for N-terminal tag placement. The flexible
linkers reduce but do not eliminate this risk.

A non-expressing design scores zero experimentally, regardless of interface
confidence.

### 6.6 Report sequence or structural novelty

Do not score epitope novelty; targeting a previously bound epitope is allowed.
Choose one primary design-novelty measure and define its reference set and
method:

- **Sequence novelty:** compare candidates with known binders and an appropriate
  broader sequence reference set, then report a defined similarity measure such
  as maximum sequence identity. Do not compare only with A5 and claim broad
  novelty.
- **Structural novelty:** compare predicted binder structures with known
  structures using a stated structural-similarity metric and reference set.

If a known binding interface was scaffolded or mimicked, disclose that rather
than calling the entire approach purely de novo.

### 6.7 Build a diverse portfolio and rank at most 50 sequences

Do not simply select the top 50 sequences by one confidence score. Cluster by
sequence, backbone or scaffold, and binding mode. Select strong representatives
from multiple clusters and, where justified, multiple epitopes.

The final ranking should combine:

```text
Correct epitope engagement
+ interface confidence
+ monomer self-consistency
+ multi-seed and orthogonal robustness
+ local conformational robustness
+ developability and binder-tag compatibility
+ sequence or structural novelty
+ portfolio diversity
```

Only the top candidates in your submitted order are tested, so document why the
ranking is constructed that way. During the hackathon, prioritise strong
examples and evidence for the demo; continue validation afterward if needed
before finalising the full set of up to 50 sequences.

---

## 7. Match the binder format to the assay

The target and binder follow different production and assay routes:

```text
Gc target: HEK293 expression → purified ectodomain with C-terminal His-tag
           → flowed in solution at pH 7.4

Binder: cell-free expression → C-terminal tag construct by default
        → Twin-Strep capture on a BLI or SPR sensor
        → association/dissociation measured as soluble Gc flows past
```

Gc is **not immobilised**, so no Gc surface is blocked by the sensor. The
binder is the immobilised ligand and Gc is the soluble analyte. Every tested
design receives expression and binding measurements.

You submit a bare binder sequence. Adaptyv normally appends flexible GGGS
linkers, split-GFP11 for expression quantification, and a Twin-Strep-tag for
purification and immobilisation. C-terminal placement is the default; request
N-terminal placement if the C-terminus is functionally important. The full
construct is documented at
https://docs.adaptyvbio.com/wiki/technologies/construct-tag-design.

Important consequences for the binder:

- It must express solubly in Adaptyv's cell-free system without relying on a
  mammalian secretory pathway.
- Small de novo miniproteins remain a pragmatic design choice because they can
  be short, cysteine-free, and stabilised by packing, not because other formats
  are unsupported.
- The C-terminus should remain clear of the paratope when default tagging is
  used.
- The target is an expected soluble monomeric fragment, not an assembled
  virion, and its conformation remains uncharacterised.

**Correction to the earlier format assumption:** Adaptyv states that its default
E. coli cell-free system is optimised for disulfide-containing proteins and has
successfully expressed scFvs, nanobodies, Fabs, and de novo proteins. It also
supports VHH as a common format and offers cell-free yeast as an alternative
for poorly expressing designs. Therefore, do **not** reject nanobodies or scFvs
merely because their canonical folds contain disulfides
([cell-free expression](https://docs.adaptyvbio.com/wiki/technologies/cell-free-protein-expression);
[supported formats](https://docs.adaptyvbio.com/docs/experiment-setup/supported-protein-formats)).

| Format | Documented Adaptyv support | Project-specific consideration |
|---|---|---|
| Miniprotein | Supported | Simple short, cysteine-free designs remain attractive |
| Nanobody (VHH) | Supported and common | Requires the complete VHH sequence; assess folding and developability normally |
| scFv | Supported | Submit the full VH–linker–VL construct; do not classify it as unsuitable solely because of disulfides |

Gc itself is heavily cross-linked: its ectodomain has 26 cysteines, with 24 in
the crystallised fragment forming 12 disulfide bonds
([PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/)). This supports
target-fold stability. It does not determine which binder format Adaptyv can
express.

For GPU-limited runs, Gc can be cropped to the targeted domain where
scientifically justified. Record exactly what was cropped and disclose it in
the pitch.

---

## 8. Tool roles

| Tool | Role in this project |
|---|---|
| [RFdiffusion](https://pubmed.ncbi.nlm.nih.gov/37433327/) | Generate binder backbone geometry against a target and hotspots |
| [ProteinMPNN](https://pubmed.ncbi.nlm.nih.gov/36108050/) | Assign sequences to generated backbones through inverse folding |
| [BindCraft](https://pubmed.ncbi.nlm.nih.gov/40866699/) | Alternative end-to-end AF2-based binder optimisation |
| [BoltzGen](https://pubmed.ncbi.nlm.nih.gov/41394589/) (preprint) | Alternative generative design for protein, peptide, and nanobody binders |
| [Boltz-2](https://pubmed.ncbi.nlm.nih.gov/40667369/) (preprint) | Predict target–binder complexes for subsequent evaluation |
| [ColabFold](https://pubmed.ncbi.nlm.nih.gov/35637307/) | AF2-based monomer folding and self-consistency checks |
| [ipSAE](https://pubmed.ncbi.nlm.nih.gov/39990437/) (preprint) | Interface-focused confidence scoring |
| [fpocket](https://pubmed.ncbi.nlm.nih.gov/19486540/) | Optional geometric pocket analysis |
| [FTMap](https://pubmed.ncbi.nlm.nih.gov/25855957/) | Optional small-probe interaction-site mapping |
| [ConSurf](https://pubmed.ncbi.nlm.nih.gov/27166375/) | Optional sequence-conservation analysis |

The Adaptyv collection of **24 open protein-design skills** provides
tool-selection, quality-control, and workflow guidance:

- Repository: https://github.com/adaptyvbio/protein-design-skills

```bash
/plugin marketplace add adaptyvbio/protein-design-skills
/plugin install adaptyv@protein-design-skills
```

Some skills can run through Modal, providing a remote-GPU option. The track
brief recommends `prompts/single_target/EGFR.md` as a workflow template. These
prompts came from Claude's binder-design campaign, which Adaptyv tested in its
laboratory; the associated case study and prior-competition resources are listed
in Section 13. Verify what each tool actually ran and inspect its outputs rather
than relying on a successful-looking transcript.

---

## 9. Suggested 24-hour schedule

The competition runs from Saturday 12:00 to Sunday 12:00. Rebase this schedule
on the actual time remaining; the ranges below are elapsed hours. The pitch/demo
is the main deliverable, so start its outline early rather than leaving all
communication to the final hours.

```text
+0–1h   Download 5LJY and 5LJZ. Identify chains. Align sequences and verify
        numbering in each file. Extract A5 contacts using a 4–5 Å cutoff.
        Assign domain boundaries and locate Gc N280 / UniProt N928.
        Start the pitch outline and record the conformational uncertainty.

+1–2h   Compare the 3D8 and A5/3G1 local patches across both structures. Run
        fpocket and, if useful, FTMap or ConSurf. Apply exposure, order,
        glycan, and assay filters. Select primary and secondary sites and
        record the two-structure rationale.

+2–8h   Generate approximately 500–2,000 initial candidates against 5LJY.

+8–15h  Predict complexes, calculate interface metrics, run the A5 positive
        control, and perform orthogonal, multi-seed, and local conformational
        robustness checks.

+15–18h Apply developability and binder-tag checks, calculate the chosen
        novelty metric, cluster for diversity, and prepare an initial ranking
        plus figures for the demo.

+18–24h Complete the main pitch/demo. Name the targeted epitopes, explain the
        two-structure comparison and novelty method, show strong examples, and
        state limitations and failure modes. Package the current ranked set.

After   Continue generation and validation if needed. Finalise at most 50 bare
        binder sequences, the tools-used note, and the submission through the
        organiser's specified route.
```

Site selection and experimental rationale cost little GPU time and have a large
effect on the result. Do them before large-scale generation, in parallel with
computational setup where possible.

---

## 10. Application claims and limitations

A binder is not automatically a drug, and binding is not the same as
neutralisation. A therapeutic would additionally require evidence for
neutralisation, stability, half-life, protease resistance, manufacturability,
delivery, immunogenicity, and safety.

There is also a target-access limitation: Gn's capping loop and the assembled
spike can shield parts of Gc, including the membrane-interacting tip, and some
epitopes are exposed only transiently. Several broadly neutralising antibodies
recognise quaternary Gn/Gc epitopes that are absent from isolated Gc. Strong
binding to the soluble Gc ectodomain therefore does not establish equivalent
access on a virion
([PMID 32937107](https://pubmed.ncbi.nlm.nih.gov/32937107/);
[PMID 37315110](https://pubmed.ncbi.nlm.nih.gov/37315110/);
[PMID 36971354](https://pubmed.ncbi.nlm.nih.gov/36971354/)).

Plausible project framings include:

- A diagnostic or assay reagent.
- A conformational research tool.
- A starting scaffold for later affinity maturation.
- A possible neutralisation hypothesis requiring substantial further validation.

Choose one framing and keep the site, format, evidence, and pitch consistent
with it. Do not claim therapeutic utility from predicted binding alone.

---

## 11. Open questions

Resolve these where time permits, and otherwise state them explicitly:

1. **Assay conformation:** The HEK293-produced Gc ectodomain is expected to be a
   monomer at pH 7.4, but its conformation has not been experimentally
   characterised. Keep this uncertainty explicit and use local two-structure
   checks rather than claiming it is pre-fusion.
2. **Available GPU budget:** This determines whether BindCraft is practical and
   whether local or remote execution is preferable.
3. **Neutralising Hantaan Gc–antibody structure:** Amass searches on
   2026-11-29 did not identify a co-crystal structure for 3G1 or 3D8, or
   another neutralising antibody bound specifically to Hantaan Gc. This is a
   search result, not proof of absence. The 2024 AH100 complex is **Hantaan Gn,
   not Gc** ([PMID 39078157](https://pubmed.ncbi.nlm.nih.gov/39078157/)). A
   related neutralising Puumala Gc antibody structure, P-4G2, does exist and
   may provide cross-species context
   ([PMID 33349334](https://pubmed.ncbi.nlm.nih.gov/33349334/)). The 3G1 and
   3D8 evidence remains peptide-mapped rather than a supplied Hantaan Gc
   co-crystal.
4. **Binder tag placement:** Do any finalists require N-terminal tagging because
   their C-terminus contributes to the paratope or would be occluded by Gc?
5. **Post-hackathon submission mechanics:** Confirm the exact sequence deadline
   and the Foundry submission workflow. The maximum is 50 sequences; winning
   teams receive Foundry access.

---

## 12. Using AI assistants responsibly

Describe the actual task truthfully: computational design and ranking of
protein binders for a public, defensive competition using a purified Gc
ectodomain. Do not conceal the viral target, and do not treat wording changes
as a way to bypass access controls.

Public Anthropic documentation checked on **2026-11-28** says:

- Safety classifiers can flag biology requests, including legitimate research,
  and false positives remain possible.
- Claude Science can pause a request or offer an automatic/manual model switch
  when safeguards fire.
- Virology and molecular design remain examples of dual-use areas in the August
  2026 biology-safeguards update.
- Eligible verified organisations can apply for Life Sciences Verification
  Program access for approved research use cases.

There is no documented wording that guarantees a request will not be flagged.
If a request is paused, use the supported retry/model-switch flow or the
appropriate authorised access route. Regardless of which assistant or model is
used, independently verify scientific claims, generated files, commands, and
completed tool runs.

---

## 13. Key references

### Structural and epitope evidence

- **Guardado-Calvo et al., 2016, *PLoS Pathogens*** — 5LJY/5LJZ, original
  pre-fusion interpretation, monomeric ectodomain, three insertion loops,
  glycosylation, disulfides, domain-III rearrangement, A5, 3G1, and 3D8.
  [PMID 27783711](https://pubmed.ncbi.nlm.nih.gov/27783711/) ·
  [DOI](https://doi.org/10.1371/journal.ppat.1005813)
- **Serris et al., 2020, *Cell*** — Gn/Gc lattice, Gc stem and domain-III
  stabilisation, and reinterpretation of 5LJY as an extended intermediate.
  [PMID 32937107](https://pubmed.ncbi.nlm.nih.gov/32937107/) ·
  [DOI](https://doi.org/10.1016/j.cell.2020.08.023)
- **Willensky et al., 2016, *PLoS Pathogens*** — Puumala Gc post-fusion
  structure and conformation-dependent 1C9 mapping.
  [PMID 27783673](https://pubmed.ncbi.nlm.nih.gov/27783673/) ·
  [DOI](https://doi.org/10.1371/journal.ppat.1005948)
- **3D8 epitope-mapping study, 2012** — Neutralising 3D8, the 882–896 15-mer,
  and alanine-scanning key residues.
  [PMID 22933664](https://pubmed.ncbi.nlm.nih.gov/22933664/) ·
  [DOI](https://doi.org/10.1099/vir.0.045302-0)
- **Domain-III/stem inhibition study, 2016** — Recombinant fragments inhibit
  hantavirus fusion and entry.
  [PMID 27414047](https://pubmed.ncbi.nlm.nih.gov/27414047/) ·
  [DOI](https://doi.org/10.1371/journal.pntd.0004799)
- **Pan-hantavirus antibody study, 2023** — Quaternary Gn/Gc epitope and
  pre-fusion stabilisation.
  [PMID 37315110](https://pubmed.ncbi.nlm.nih.gov/37315110/) ·
  [DOI](https://doi.org/10.1126/scitranslmed.adg1855)
- **New World antigenic-mapping study, 2023** — Gn/Gc-interface antibodies and
  Gc-domain-I-targeting SNV-24.
  [PMID 36971354](https://pubmed.ncbi.nlm.nih.gov/36971354/) ·
  [DOI](https://doi.org/10.7554/eLife.81743)
- **AH100 structural study, 2024** — Neutralising antibody bound to Hantaan
  **Gn**, not Gc.
  [PMID 39078157](https://pubmed.ncbi.nlm.nih.gov/39078157/) ·
  [DOI](https://doi.org/10.1128/jvi.00883-24)
- **P-4G2 structural study, 2020** — Related neutralising antibody bound to
  Puumala Gc.
  [PMID 33349334](https://pubmed.ncbi.nlm.nih.gov/33349334/) ·
  [DOI](https://doi.org/10.7554/eLife.58242)
- **Humoral-immunity review, 2020** — Hantavirus neutralising epitopes and
  antibody response.
  [PMID 32669473](https://pubmed.ncbi.nlm.nih.gov/32669473/) ·
  [DOI](https://doi.org/10.1128/mSphere.00482-20)
- **Organiser clarification from Tudor at Adaptyv** — Supersedes the PDF on
  structural interpretation, assay construct and conditions, immobilisation,
  submission limits and timing, and novelty criteria. The exact assay
  conformation remains uncharacterised.

### Design and scoring methods

- **RFdiffusion:** [PMID 37433327](https://pubmed.ncbi.nlm.nih.gov/37433327/) ·
  [DOI](https://doi.org/10.1038/s41586-023-06415-8)
- **ProteinMPNN:** [PMID 36108050](https://pubmed.ncbi.nlm.nih.gov/36108050/) ·
  [DOI](https://doi.org/10.1126/science.add2187)
- **BindCraft, peer-reviewed:** [PMID 40866699](https://pubmed.ncbi.nlm.nih.gov/40866699/) ·
  [DOI](https://doi.org/10.1038/s41586-025-09429-6)
- **BoltzGen, preprint:** [PMID 41394589](https://pubmed.ncbi.nlm.nih.gov/41394589/) ·
  [DOI](https://doi.org/10.1101/2025.11.20.689494)
- **Boltz-2, preprint:** [PMID 40667369](https://pubmed.ncbi.nlm.nih.gov/40667369/) ·
  [DOI](https://doi.org/10.1101/2025.06.14.659707)
- **ColabFold:** [PMID 35637307](https://pubmed.ncbi.nlm.nih.gov/35637307/) ·
  [DOI](https://doi.org/10.1038/s41592-022-01488-1)
- **ipSAE, 2025 preprint:** [PMID 39990437](https://pubmed.ncbi.nlm.nih.gov/39990437/) ·
  [DOI](https://doi.org/10.1101/2025.02.10.637595)
- **ipSAE extension, 2026 preprint:** [PMID 43060432](https://pubmed.ncbi.nlm.nih.gov/43060432/) ·
  [DOI](https://doi.org/10.64898/2026.11.02.763449)
- **fpocket:** [PMID 19486540](https://pubmed.ncbi.nlm.nih.gov/19486540/) ·
  [DOI](https://doi.org/10.1186/1471-2105-10-168)
- **FTMap:** [PMID 25855957](https://pubmed.ncbi.nlm.nih.gov/25855957/) ·
  [DOI](https://doi.org/10.1038/nprot.2015.043)
- **ConSurf:** [PMID 27166375](https://pubmed.ncbi.nlm.nih.gov/27166375/) ·
  [DOI](https://doi.org/10.1093/nar/gkw408)

### Public-health sources

- [WHO hantavirus fact sheet, 2026](https://www.who.int/news-room/fact-sheets/detail/hantavirus).
- [WHO pathogens prioritisation framework, 2024](https://www.who.int/publications/m/item/pathogens-prioritization-a-scientific-framework-for-epidemic-and-pandemic-research-preparedness).
- [WHO Disease Outbreak News, 2 July 2026](https://www.who.int/emergencies/disease-outbreak-news/item/2026-DON611).
- CDC hantavirus resources, as named by the original track brief.

### Target and competition resources

- UniProt `P08668`: https://www.uniprot.org/uniprotkb/P08668
- PDB `5LJY`: https://www.rcsb.org/structure/5LJY
- PDB `5LJZ`: https://www.rcsb.org/structure/5LJZ
- Adaptyv assay documentation: https://docs.adaptyvbio.com
- Adaptyv cell-free expression:
  https://docs.adaptyvbio.com/wiki/technologies/cell-free-protein-expression
- Adaptyv supported protein formats:
  https://docs.adaptyvbio.com/docs/experiment-setup/supported-protein-formats
- Adaptyv construct and tag design:
  https://docs.adaptyvbio.com/wiki/technologies/construct-tag-design
- **Nipah results and submission analysis:** the closest previous challenge,
  also targeting a viral surface glycoprotein; includes the ipSAE-pipeline
  reference relevant to this workflow.
- **“Has binder design been solved?”**: analysis of which methods won the EGFR
  competition and the case-study context for the published EGFR prompt.
- **“Can LLMs design proteins?”**: agents compared with human teams in a
  one-day hackathon.
- **Protein Optimization 101 and 102:** choosing designs when only a small
  number can be tested.
- **Design methods on Proteinbase:** tested designs linked to their methods and
  laboratory results, useful for calibrating generation and ranking decisions.

### AI-assistant documentation checked on 2026-11-28

- Claude Science safeguards:
  https://claude.com/docs/claude-science/safeguards
- Anthropic's approach to user safety:
  https://support.claude.com/en/articles/8106465-our-approach-to-user-safety
- August 2026 biology-safeguards update:
  https://www.anthropic.com/news/improving-fable-5-s-biology-safeguards
- Life Sciences Verification Program:
  https://www.anthropic.com/news/life-sciences-verification-program
- Anthropic's published protein-design research:
  https://www.anthropic.com/research/Claude-accelerates-protein-design

---

## 14. Working principles for the next session

1. Verify residue numbers against the actual files before using them.
2. Separate established observations from inferences and recommendations; do
   not call 5LJY genuine pre-fusion or claim to know the assay conformation.
3. Choose the epitope before committing large amounts of GPU time and compare
   its local geometry in 5LJY and 5LJZ.
4. Do not let one predicted confidence metric make the entire decision.
5. Check binder developability, C-terminal tag compatibility, and sequence or
   structural novelty before final ranking.
6. Preserve sequence and binding-mode diversity in the final portfolio of at
   most 50 bare binder sequences.
7. Treat the pitch/demo as the main hackathon deliverable and name the targeted
   epitopes explicitly.
8. Explain what could fail, including assay conformation, epitope flexibility,
   expression, tag placement, target accessibility, and the difference between
   binding and neutralisation.
