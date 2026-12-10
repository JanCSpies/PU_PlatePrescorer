# Methods — from literature reactions to a ranked plate

This document describes what the code does, stage by stage: what each stage reads and writes, the
rule it applies, why I chose that rule, and how the result is checked. The shape of the pipeline
in general (layers, the contract of a step, where each choice lives) is in `architecture.md`.

A few words used throughout. **HTE** is high-throughput experimentation: many small reactions run
side by side on a well plate. **P**, the positives, are substrate pairs the literature reports as
working. **U**, the unlabeled pairs, are the pairs a laboratory could put on a plate that nobody
has reported; their outcome is unknown. Learning from P and U alone, with no confirmed failures,
is positive–unlabeled (PU) learning. **BH** is Buchwald–Hartwig amination. A molecule's identity is
its **InChIKey**: `key_stereo` is the full key, `key_flat` its first block, which ignores
stereochemistry. A **space** is the list of substrates a laboratory can reach for one reaction
class; its **grid** is every role-A substrate paired with every role-B substrate.

## Overview

The question is practical: from the bottles a laboratory holds, which pairs should go on a plate
so that more of its wells work than if the pairs were drawn at random? Two reaction classes are
built: amide coupling (carboxylic acid + amine) and Buchwald–Hartwig amination (aryl halide +
amine). Every class is a two-substrate coupling with one bond formed between two reacting atoms,
because a plate is a matrix of role-A bottles (rows) against role-B bottles (columns).

```
 literature files ─ 1 ingest ─ 2 rsmi ─ map ─ 3 mapped ─ 4 clean ─ 5 classify ─ 6 standardise
                                                                                     │
                                                         7 positives: P and reported pairs
                                                                                     │
 inventory export ─ library (a space) ─ select (a campaign's limits) ─ F features ─ S score
                                                                                     │
                                       plate (model and random) ─ plate read (once, frozen)
```

| stage | script | config | output under the output root |
|---|---|---|---|
| 1 ingest | `ingest.py` | — | `<source>/1_records` (Pistachio: `private/pistachio/`) |
| 2 rsmi | `rsmi.py` | — | `<source>/2_rsmi` |
| map | `map_missing.py`, `map_shard.py` | paths file | `cache/rxnmapper-<version>/part-*` |
| 3 mapped | `mapped.py` | paths file | `reactions/3_mapped` |
| 4 clean | `clean.py` | `clean.yml` | `reactions/4_clean/part-*` |
| 5 classify | `classify.py` | `classes/<class>.yml` | `reactions/5_classified/part-*` |
| 6 standardise | `standardise.py` | `standardise.yml`, class files | `reactions/6_standardised/part-*` |
| 7 positives | `positives.py` | class file | `positives/<class>/` |
| library | `library.py` | class file, `standardise.yml` | `private/spaces/<class>/<space>` |
| select | `select_space.py` | `campaigns/<stem>.yml` | `private/spaces/<class>/<stem>` |
| F features | `features.py` | `features.yml` | `private/features/<class>/<space>` |
| S score | `score.py` | `models/<stem>.yml` | `private/scores/<class>/<space>/<stem>` |
| plate | `plate.py` | `plate.yml` | `private/plates/<class>/<space>/<stem>` |
| plate read | `plate_read.py` | `plate_read.yml`, a freeze file | `private/plate_results/<class>/<space>/<stem>.report.json` |

Stages 1 and 2 run once per source. Stages 3 to 6 run once per distinct reaction for all sources
together: the same reaction often arrives from several sources (a patent's application and its
grant, a reaction in USPTO and in ORDerly), and mapping and cleaning it once per source would
multiply the cost without adding information. Stage 7 joins the reactions back to their records,
so every positive pair keeps the record IDs it came from.

## What every stage does the same way

- **One table in, one table out.** Each stage writes `X.parquet`, `X.rejected.parquet` (every lost
  row with its reason) and `X.report.json`: rows in, rows out, rejects by reason, the git commit, a
  hash of the code (`io.code_sha256`, the same for the same code on any machine), the sha256 of
  every config it read and the versions of RDKit, rxnutils and the other packages. A table is
  written under a temporary name and renamed when complete, so a stopped run never leaves a table
  that looks finished.
- **A config key the code does not read stops the run.** Every loader refuses a missing, unknown or
  wrongly typed key, so a typo or a forgotten setting fails loudly instead of being ignored.
- **Identity by key.** Every molecule, from the literature or from a shelf, goes through one
  standardisation, so the same molecule has the same key on both sides. A pair is matched on its
  flat keys wherever stereochemistry is invisible to the model.
- **Provenance travels with the row.** Every record keeps its source, source ID and original
  strings, and a `licence` label (`open`, `licensed`, or `internal` for the laboratory's own
  inventory). When rows merge, the strictest label wins (`io.strictest_licence`, the one place this
  rule lives). The label records origin; it filters nothing.
- **Later stages check the earlier ones by hash.** The reports of stage 7, select, F, S and the
  plate record the sha256 of the table they describe, and stage S, the plate and the plate read
  refuse a table its report does not vouch for
  (`io.vouched_report`). Stage S, the plate and the plate read also compare the hashes of the
  configs and inputs the earlier stage recorded, so files from two different runs are never mixed.
- **Paths come from arguments or a paths file**, never from code. `configs/paths/example.yml` is the
  template: the output root, the Python of the mapping environment and the mapping batch size.

## Stage 1 — ingest

**Input:** one source file, read in place. **Output:** `1_records` — one `ReactionRecord` per
reaction: `source`, `source_id`, `licence`, `reactants`, `agents`, `solvents`, `products` (SMILES as
given), the source's own reaction string, temperature, time, `yield_pct`, `yield_kind` (`isolated`,
or `isolated_calculated` for a yield the source computed from masses), `year` and
`source_document`. `record_id = "source:source_id"`.

**Rule.** An adapter only reads and reshapes; it does no chemistry. A row it cannot read becomes a
rejected row with a reason. Missing values are null, never `""` or `"nan"`. A text yield is read by
one function, `yield_from_text`: strip one trailing `%`, read a plain decimal, anything else is
null; a row is never rejected for its yield, because the yield rules belong to stage 7. The roles
a source gives (`agents`, `solvents`) are kept for comparison only: the roles used downstream come
from the atom mapping, because source role columns disagree with each other and with the chemistry
(Wigh et al. 2024).

| source | licence | what is read |
|---|---|---|
| `uspto_grants`, `uspto_applications` | open (CC0) | `ReactionSmiles` split into its three fields; the author's text yield, else the calculated one |
| `choriso` | open | `canonic_rxn`; a yield of 0.0 (44 % of rows) means "not reported" and is never used as a failure |
| `orderly` | open | the ORDerly tables; it brings no reaction USPTO lacks, so it is hashed but not mapped, and joins its reactions at stage 7 to add yields |
| `pistachio` | licensed | the raw JSON lines, read one archive member at a time (22 M records do not fit in memory) |
| `journals` | licensed | our group's extraction of reactions from journal supporting information, listed and hashed by `journals_manifest.py`; not yet publicly released |

A journals step whose catalyst has no structure is refused (`catalyst_without_structure`): it
could be copper or nickel, which the BH element rule must see. The sources whose records may
become positives are listed in `ingest.LITERATURE_SOURCES`.

**Check.** Each adapter is tested on a few hand-checked rows of open data (`tests/data/`); the
record table round-trips through Parquet with an explicit schema.

## Stage 2 — one canonical reaction string

**Input:** `1_records`. **Output:** `2_rsmi` — `record_id`, `licence`, `rsmi`, `rsmi_hash`.

**Rule.** Every molecule of the record (reactants, agents, solvents) goes left of `>>`, products
right; each is parsed and written as RDKit canonical SMILES without atom-map numbers, each side
sorted. Nothing else changes, so this is not standardisation. `rsmi_hash`, the sha1 of that string,
is the identity of a reaction in stages 3 to 6 and the key of the mapping cache. An unparsable
molecule rejects the record (`unparsable`). A dative bond (`->`) contains the field delimiter, so
every reader of a reaction string uses one splitter, `record.reaction_fields`.

**Check.** The report counts distinct hashes per source. Large sources are read in batches and,
optionally, in several processes; output order equals input order.

## Mapping and stage 3

**Input:** the `rsmi_hash, rsmi` columns of every source's `2_rsmi`. **Output:** the mapping cache
`cache/rxnmapper-<version>/part-*.parquet` (`rsmi_hash, rsmi, mapped_rsmi, confidence`), and
`reactions/3_mapped`, one row per distinct hash of the sources read.

**Rule.** Every reaction is mapped by RXNMapper, the most accurate open atom mapper on a curated
reference set (Lin et al. 2022); the source's own mapping is not used. RXNMapper 0.4.3 runs through
rxnutils' mapping script in its own Python 3.12 environment. `map_missing.py` writes the hashes not
yet cached into shards; `map_shard.py` maps one shard (one GPU array task on the cluster) and adds
it to the cache as a new part file, so no file is ever edited. A failure (confidence 0, or no atom
map in the output) is cached too, so it is not retried on every run. `mapped.py` writes
`3_mapped` and puts failures into the rejected table as `mapping_failed`.

**Check.** A shard of at least 20 rows with more than 5 % failures raises and is not cached: an
environment failure (out of memory, a tokenizer error) would otherwise look like unmappable
reactions and never be retried. A killed shard is finished by its retry, which compares hashes
before it maps anything. `mapped.py` stops when a hash is missing from the cache or cached twice,
and its report names the sources it read: stage 7 refuses to run unless every one of them is read
or named as left out.

## Stage 4 — clean

**Input:** `reactions/3_mapped`. **Output:** `reactions/4_clean/part-*`, then a summed report.

**Rule.** The rxnutils actions of `configs/clean.yml`, in order: remove "products" that are an
unchanged reactant; move every molecule that gives no atom to the product to the reagent side;
remove atom maps that never reach the product; count components; count unmapped product atoms;
count the bonds formed and broken in the condensed graph of reaction (CGR, the mapped reactants and
products laid over each other). Roles therefore come from atom contribution, the same way for every
source (Schneider et al. 2016), and standardisation is done only after mapping, because RXNMapper
reorders and rewrites molecules (Gimadiev et al. 2021). Desalting and neutralising stay off here.
Rejects: `no_product`, `no_reactant`, `no_cgr`.

**Check.** The stage runs as array tasks over row ranges; each part is written atomically under a
file lock, and `--check` requires kept + rejected = rows of `3_mapped` with every hash exactly once
and one config for all parts.

## Stage 5 — classify

**Input:** `reactions/4_clean`. **Output:** `reactions/5_classified/part-*`, one row per
(reaction, class match): `rsmi_hash, class, substrate_a, substrate_b, n_reactants, n_products,
n_dynamic_bonds, clean_rsmi, graph_status`.

**Rule.** One YAML file per class (`configs/classes/`) names two roles, each a SMARTS with its
reacting atom marked `:1`; the engine takes every bond formed between atoms of two different
reactant molecules and keeps it when each role SMARTS matches its molecule at that atom. The
SMARTS are charge-tolerant because this stage runs before standardisation.

- **Amide acid:** `[CX3;$([CX3][#6]):1](=O)[OX2H1,OX1-]`. The acyl carbon must carry a carbon:
  carbonic acid, carbonates and carbamic acid are not carboxylic acids (IUPAC Gold Book), and I
  leave formic acid out because a formylation is not the chemistry the plate runs.
- **Amide amine:** an N–H that is not on C=O, C=S, C=N, C≡N, N or O, nor on S, P, Si, B or an
  aromatic N. Sulfonamides, amidines, guanidines, thioamides, hydrazines, hydroxylamines,
  silylamines and aminoboranes are not amines of this class.
- **BH electrophile:** `[c:1]-[Cl,Br,I;D1]`. The halogen must have one bond: an iodine(III)
  reagent (PIDA, Dess–Martin periodinane, a diaryliodonium) is an oxidant, not an aryl halide.
- **BH amine:** a neutral, non-aromatic N with one or two hydrogens, bonded to carbon and to no
  other heavy element, and not an amide, thioamide, amidine or nitrile N.

**The product check** is recorded as `graph_status` and applied in stage 7. For BH
(`exact_product_check: true`) the expected product is rebuilt from the two mapped reactants and
compared with the whole product graph, so a second change in the same step or an ambiguous site
does not pass. For amide (`formed_bond_smarts: [#6][#6X3:1](=O)[#7:2]`) the product must show
R–C(=O)–N, R a carbon, at the bond the reaction forms, not anywhere in the product; formamides,
ureas and carbamates fail. An amide record whose carbon skeleton changes bond order between
reactant and product, other than by a tautomer that keeps every hydrogen, gets
`carbon_bond_order_changed`: such a record draws a saturated acid with an unsaturated amide or the
reverse, and is a wrong record. Rejects: `unparsable`, `no_formed_bond` (one-substrate and
intramolecular reactions), `no_class`.

**Check.** Test cases named after the chemistry (carboxylate, ammonium salt, sulfonamide, Weinreb
amide, hydrazide, lactam); `--check` requires matched and rejected hashes together to equal
`4_clean`, each hash in one of the two.

## Stage 6 — standardise

**Input:** `reactions/5_classified`. **Output:** `reactions/6_standardised/part-*`: the two
substrates and the product with their keys, `condition_key`, `reagent_elements`, the counts of
stage 5, `graph_status` and `std_version`.

**Rule.** `standardise/molecule.py` is the one standardiser. A substrate is parsed, stripped of atom
maps, reduced to its largest organic fragment and neutralised with RDKit's `Uncharger`
(carboxylate → acid, ammonium → amine; nitro and quaternary N stay). Agents and solvents keep whole
ions and get the synonyms of `configs/standardise.yml`: HATU's historical O-form is rewritten as
its real guanidinium N-oxide structure (Valeur and Bradley 2009), so both drawings give one key.
A class may name its own substrate policy: BH uses `bh-mol-v2`, which drops only the listed
counter-ions (hydrogen halides, water, TFA, sulfuric, methanesulfonic and carbonic acid),
deprotonates a protonated nitrogen, and refuses anything else that stays in several pieces
(`fragment_ambiguous`). I chose that because amines are bought as salts: refusing every salt would
lose 13.7 % of the stockroom's BH amines, and picking the largest fragment would guess which piece
reacts. The BH product is read by the same policy.

The **condition key** is the sorted set of standardised reagents from the reagent side of the
mapped reaction, counter-ions such as chloride, PF6⁻ and BF4⁻ dropped; null when a reagent cannot be
read, empty when none is reported. **`reagent_elements`** is the set of elements on the raw
reagent side, kept separately because the condition key drops counter-ions and is null on any
unreadable reagent, which would hide palladium on thousands of BH records.

**Check.** A row that fails is written to the rejected table with every failing molecule named,
and the stage continues; rows in = rows out + rejected, per part and in total.

## Stage 7 — positives and reported pairs

**Input:** `reactions/6_standardised` for one class, joined back to records through each source's
`2_rsmi` and `1_records`. **Output:** `positives/<class>/positives.parquet`,
`positives.rejected.parquet`, `reported.parquet` and `positives.report.json`.

**Rule.** Every filter runs on stage-6 row × record, and each row keeps its first failing reason,
in this order: `dynamic_bonds` (not exactly the two bonds changed of a clean coupling),
`n_products` (not exactly one), `graph_not_confirmed`, the element rule (`unreadable_reagents`,
`no_required_element`, `excluded_element`), `multiple_groups`, then the yield: `yield_out_of_range`
(outside (0, 100]), `below_min_yield`, `no_yield`.

- **Yield ≥ 20 %** for both classes, the success line of earlier PU work on reactions (PAYN, J. Am.
  Chem. Soc. 2026, 148, 15066) and of Genheden et al. (2022). A yield of 0 or above 100 says
  nothing: above 100 it is not a yield, and a reported 0 is far more often an empty field than a
  measurement.
- **BH needs palladium recorded in any role of the record, and no copper or nickel.** Sources
  rarely type palladium as the catalyst, and Fitzner et al. (2020) filter BH records by the metal
  for the same reason. Without palladium, 80 % of the electrophiles are activated for SNAr, a
  different chemistry. A null `reagent_elements` fails closed (`unreadable_reagents`).
- **One reactive site per substrate:** each substrate has exactly one group of its own role and
  none of the other (`classify.groups.single_site_role`, the same function the library uses).
  With a second halide or a second amine the model would have to learn which site reacted.

A pair is **positive** when at least one of its records passes every filter. Pairs are
deduplicated after standardisation on (class, family, `key_a_stereo`, `key_b_stereo`); each keeps
`n_reports`, `n_below_min`, sources, record IDs, first year, the largest yield and the strictest
licence. A kept row is written once as family `all` and once more for each **condition family**
whose recipe its condition key contains in full (extra reagents allowed). A family may list the
same recipe drawn two ways: caesium carbonate appears as one salt or as its ions.

- **Amide: HATU, DIPEA, DMF. BH: Xantphos with caesium carbonate, any palladium source, any
  solvent.** The plate runs one recipe, so the model can be trained on the reactions reported
  under that recipe. I chose the recipes by chemistry, not by their literature hit rate, which
  mixes what is published with which substrates chemists chose. For BH I rejected Pd-dba with
  P(t-Bu)3 and sodium tert-butoxide: a strong alkoxide base attacks the esters and enolisable
  ketones common on a shelf, which caesium carbonate leaves intact (Surry and Buchwald 2011;
  Ruiz-Castillo and Buchwald 2016). The palladium source and the solvent are pooled because fixing
  them moves the literature hit rate by about one point and cuts the training pairs by nearly half.

**Reported pairs** (`reported.parquet`) are every pair with a report of the class, positive or
not, labelled `positive`, `negative` (every record fails only on `below_min_yield`) or
`unlabeled`. A pair seen only in rows that are another chemistry (no palladium, copper or nickel,
or a product check that found another product) is not a report of the class and is not listed.
Stage S removes every reported pair from U, because each is a known reaction of the class.

**Check.** The run stops instead of silently lowering a count: when a source stage 3 mapped is
neither read (`--sources`) nor named with `--retired` (whose rows are then dropped and counted),
when `--sources` names something that is not a literature source, when a reaction has no record,
when stage 6 is incomplete, or when stage 5 or 6 ran under another class file or standardisation
config than today's. The report gives rejects per reason (records and pairs), pairs per family,
pairs at yield cut-offs of none, 10 and 20 %, substrates lost to the one-site rule per role, and
the hashes of both tables and the class config, which stage S checks.

## The library — an inventory as a space

**Input:** the laboratory's inventory export (an Excel workbook, one row per container).
**Output:** `private/spaces/<class>/<space>.parquet`, one row per compound (`key_stereo`): role,
standardised SMILES, keys, number and IDs of its containers, the containers' own SMILES
(`source_smiles`), first name and CAS, `std_version`, `licence = "internal"`.

**Rule.** A container's SMILES goes through the class's own substrate policy, the same as P's, so
shelf and literature keys agree. It is refused, first reason that applies, as: `no_smiles`; the
standardiser's reason; `metal_salt` (the dropped counter-ion holds an element outside
`droppable_elements` of `configs/standardise.yml`: lead acetate must not enter as acetic acid);
`anionic_substrate` (a fragment whose carbon and nitrogen carry a net negative charge, a base or an
organometallic held as an ion pair: sodium amide would otherwise arrive as ammonia); `no_role`,
`both_roles` or `multiple_groups` by the one-site rule of P; `role_in_counter_ion` (another
fragment of the bottle holds a group of either role: ammonium acetate would put ammonia in a
well filed as acetic acid). A space name is lower-case letters, digits and underscores, and
`io.space_path` is the one place that turns it into a path; a second inventory is a second name
and needs no code.

**Check.** The rejected table lists every refused container with its reason; the report counts
compounds and containers per role and how many compounds per role the literature P also holds.

## Select — a campaign's limits on a space

**Input:** a campaign file (`configs/campaigns/<stem>.yml`) and the space it names. **Output:** the
space `<stem>`, its rejected compounds with a reason, and a report holding the hashes of the space
read, the table written and the campaign file.

A laboratory's assay limits what it can measure. These limits narrow the laboratory's own space,
never the literature: P is built once for the class and is not cut by any campaign.

**Rule**, first that applies per compound:

1. `excluded_element:<symbol>`: the substrate, or any of its containers' own SMILES (counter-ions
   included, so a mesylate or sulfate salt counts), holds an excluded element. The two GC campaigns
   exclude sulfur, because sulfur poisons the methanizer of the GC detector cumulatively (Beach et
   al. 2017); excluding every sulfur substrate is the conservative choice.
2. The reason of an `excluded_compounds` entry, matched by flat key (amide: ammonia, a gas).
3. `retained_acid`: the product would keep a free carboxylic, sulfonic or phosphonic/phosphoric acid
   (`retained_acid_groups`), which a GC column does not elute without derivatisation; the reacting
   group itself does not count.
4. `charged_product`: what the compound brings into the product has a net formal charge, so the
   product is a salt (a zwitterion whose carboxylate couples keeps its cation). A nitro group sums
   to 0 and passes.
5. `no_partner_under_cap`: every product the compound makes with a compound of the other role is
   heavier than `max_product_mass`; it could only fill wells that are not run.

**The product is built and weighed** (`library/product.py`). Each role names a `leaving_atom` in the
class file (the acid's OH oxygen, the halide, or `H` for one hydrogen of the amine nitrogen). The
substrate gets explicit hydrogens, loses the leaving atom with its hydrogens (or one hydrogen of the
reacting atom), the two reacting atoms are bonded, the product is sanitised, and its RDKit `MolWt`,
rounded to 1e-6 g/mol, is compared with the cap; a pair at the cap is kept. A product that is not
one sanitised molecule raises. **I set the cap at 350 g/mol** for both GC campaigns. No literature
gives a mass limit for GC elution, which is set by boiling point and polarity (Alygizakis et al.
2022), so mass is a proxy and the value is my choice for this method. The cap costs pairs: on the
2026-12-10 shelf it puts 70,916 of the 210,881 amide pairs (34 %) and 17,670 of the 169,126
Buchwald–Hartwig pairs (10 %) over the cap.

**The pair limit** needs two compounds, so it is applied in stage S: a pair over the cap becomes a
known pair with the reason `product_over_cap`.

**Check.** The leaving atoms were checked against the recorded products of P: the built product's
mass agrees within 0.05 Da for 99.6 % of amide and all BH pairs, every mismatch a hydrogen-count
error of the record. The report lists excluded keys the space does not hold, so a mistyped key is
visible.

## Stage F — features

**Input:** the positives (structure columns only, every family) and one space. **Output:**
`private/features/<class>/<space>.parquet`, one row per substrate (`key_stereo`): role, SMILES,
`morgan_near` (a 2,048-bit Morgan count fingerprint, radius 2, stored as uint8), `n_heavy_atoms`,
and `in_positives` / `in_space`.

**Rule.** The fingerprint is rooted on every atom within a set number of bonds of the reacting atom
(the `:1` atom of the role SMARTS), so it describes the substrate around the site that reacts; no
chirality, so two enantiomers get the same row of features. The distance is set per class by a
label-free rule: the smallest distance whose share of grid pairs with a unique pair of
fingerprints is within 5 percentage points of the best any distance reaches. Smallest, because
every extra bond costs extrapolation onto shelf compounds; within a margin of the best, because the
reachable maximum differs per class. At distance 0 only 2 % of the amide grid was resolved, and the
top 96 pairs shared one score with 1,300 others. The rule needs no label, so it can be applied to a
class with no HTE data. It gives 5 bonds for amide (86.5 % of the grid resolved against a best of
90.6 %) and 4 for BH (90.2 % against 94.0 %), in `configs/features.yml`.

The size (`n_heavy_atoms`) is written beside the fingerprint and is never a feature: size alone
tells literature substrates from shelf substrates, and as a feature it would let the model rank by
size.

**Check.** The report records the class, the space, the whole feature config, the hashes of the
positives and the space, and a digest of the class file's content. Stage S refuses a feature table
built for another class, space, positives table, class rule or feature setting, or whose report
does not vouch for its bytes.

## Stage S — scoring

**Input:** the positives, the reported pairs, a space and its feature table; a model config
(`configs/models/<stem>.yml`); for a space the select step wrote, the campaign file that wrote it.
**Output:** `private/scores/<class>/<space>/<stem>.parquet`, one row per unlabeled pair (keys, the
two SMILES, `score`, `fold`, `std_version`, `licence`), the known grid pairs with their reason as
the rejected table, and a report.

**Rule**, in this order:

1. **P** is the positives of the config's `p_width` (a condition family of the class, or `all`),
   one row per flat pair: the fingerprints do not see stereochemistry, so two stereoisomers are
   one training example and never sit in two folds.
2. **The grid** is every role-A substrate of the space with every role-B one.
3. **U** is the grid without the known pairs. A pair in this run's P leaves as `pair_in_p`; a pair
   reported for the class but not in this P (another recipe, a low or missing yield) leaves as
   `pair_reported`. A reported pair that failed under another recipe is not a failure under this
   one, and a pair that worked is not unlabeled, so neither is used as U. With a campaign, every
   pair whose product is heavier than the cap leaves as `product_over_cap`, a known one too: its
   well cannot be measured, whatever made it known. Known pairs are neither fitted nor ranked.
4. **The fit.** A scikit-learn `HistGradientBoostingClassifier` is fitted on P (target 1) against
   all of U (target 0, one row per flat pair), on the two substrates' fingerprints side by side.
   I do not first pick "reliable negatives" from U: on these shelves such a step called nearly all
   of U negative, so it amounted to P against all of U with an extra fit and three settings.
   `max_iter: 200` and `early_stopping: false` are written out, because scikit-learn otherwise
   turns early stopping on above 10,000 rows and holds a tenth of the rows out of the fit.
5. **Size weights, always on.** Literature pairs are larger than shelf pairs (median 33 heavy atoms
   against 21 to 22). A positive weighs (share of U in its pair-size bin) / (share of P in it); a U
   pair weighs 1. The bins start as U's deciles of summed heavy atoms and merge left to right until
   each holds at least `size_bin_min_positives` (200) positives and one U pair. The weights average
   1 over P, so P keeps its total weight against U and only its size distribution changes.
   `class_weight` is refused, because it would rescale these weights.
6. **Out of fold.** Five folds, stratified and shuffled with the seed; the size weights are built
   inside each fold from its training rows. Every row is scored by the fold model that did not see
   it, and that probability is the `score`. A flexible learner scored on rows it was fitted on
   partly memorises their 0 label; scored out of fold, that does not arise. There is no threshold
   and no second fit. Stereoisomers of a pair share its score.

The two configs are `pu_hgb_hatu.yml` (amide, `p_width: HATU_DIPEA_DMF`) and `pu_hgb_xantphos.yml`
(BH, `p_width: Xantphos_Cs2CO3`), both with `size_bin_min_positives: 200`, `n_folds: 5` and one
seed for the folds and the learner.

**Check.** Before reading, stage S requires that the positives and the reported table are one
stage-7 run's and were built under today's class file, that the feature table belongs to this run,
that every positive pair of every family is in the reported table, and that all inputs share one
`std_version`. It refuses a width the class does not declare or that selects no positive, a class
with fewer rows than folds, and too few positives for one size bin. The report holds, without any
outcome: the grid size and known pairs per reason; the score deciles of P and U; the number of
distinct scores and the largest tie; the Spearman correlation of score with pair size; per fold its
rows, median score and share of the best 1 % of U (each near one fifth when no fold model runs
high); the size bins, extreme weights and effective number of positives; and
`in_grid_positive_auc`, the rank AUC of the positives that are pairs of the grid over U, the
closest thing the literature has to a positive hidden in U (0.5 means the model ranks them like any
unlabeled pair). It is a description of the ranking, not a measure of success.

## The plate

**Input:** a score table, its known pairs and the model config, each checked against the stage S
report. **Output:** `private/plates/<class>/<space>/<stem>.parquet`, one row per well (`arm`,
`well`, the keys, the two SMILES, `score`, `known_reason`), and a report.

A plate is a full matrix, `n_a` = 8 role-A bottles (rows A to H) by `n_b` = 12 role-B bottles
(columns 1 to 12), because every well of a row shares one stock solution and every well of a column
another. The best 96 pairs of a ranking are not a matrix (for amide they were 96 acids with 3
amines), so a rule turns the ranking into one.

1. **Utility.** Every pair of the grid gets its percentile rank among the unlabeled pairs; a known
   pair gets 0: it may sit on the plate, but it is not a new experiment.
2. **One bottle per compound.** Selection is over the first stereo key of each flat key: two
   stereoisomers share a score, and a plate with both would spend a row on one compound.
3. **Model plate.** From every role-B bottle: the 8 role-A bottles that rank best with it, then the
   12 role-B bottles that rank best with those. From every role-A bottle: the 12 role-B bottles
   that rank best with it, then the 8 role-A bottles that rank best with those. The matrix with the
   largest summed utility wins; among equals the first found. One pass per start: iterating to a
   fixed point gained at most 0.0003 in mean rank. Rows and columns together explain about 0.91 of
   the variance of the ranks, so a good matrix exists.
4. **Random plate.** 8 role-A and 12 role-B bottles drawn uniformly without replacement from the
   same bottles, with the seed of `configs/plate.yml`. It does not depend on the model.
5. **Known wells stay.** A known well keeps its place with its reason and no score; it is not part
   of the hit rate. A `product_over_cap` well is not run at all.

A bottle missing from the physical shelf is added to the campaign's `excluded_compounds` with its
reason, and the select step, the features, the scores and both plates are run again by the same
rules; a plate is never changed by hand.

**Check.** The report gives per arm the wells, unlabeled wells, known wells per reason, and the mean
and lowest rank of the unlabeled wells; the number of wells the two plates share; and the hashes
of the inputs and of the plate table.

## The plate read

**Input:** a plate table (checked against its report and against the class, space and model config
it was picked for), a freeze file, and an outcomes table with one row per pair run:
`key_a_stereo`, `key_b_stereo`, `status` (`measured` or `failed_assay`), `product_confirmed`,
`yield_pct`. **Output:** `private/plate_results/<class>/<space>/<stem>.report.json`.

The read is fixed before any well runs, so it cannot be chosen after the hit rates are seen.
Before the plate runs I write a freeze file and commit it. It holds exactly three keys:
`readout_config_digest` (the content digest of `configs/plate_read.yml`), `code_sha256` (the hash
of the code that will read) and `plates`, mapping `<class>/<space>/<stem>` to the sha256 of each
plate table. The read refuses another plate, readout config or code, and refuses to overwrite an
existing result: each plate is read once, from the frozen commit.

1. **A hit** is a well whose product is confirmed and whose yield, in % of the limiting substrate,
   is at least `hit_min_yield_pct` (20 %, the same line as the positives). A failed assay (no usable
   analytical trace) is missing, never a miss. A known well is run, because its row and column are
   on the plate anyway, but it is out of every rate; a `product_over_cap` well is not run and needs
   no outcome.
2. **Hit rate per arm:** hits over measured unlabeled wells, with two bounds beside it, every
   missing well a miss and every missing well a hit.
3. **Interval.** Wells of one row share a role-A bottle and wells of one column a role-B bottle, so
   the 96 wells of an arm are far fewer than 96 independent tries, and a test over wells (Fisher,
   chi-square) would claim differences that are not there. The bottles are therefore random
   effects. Per arm the variance of the hit rate is a row, a column and a well term, estimated by
   Henderson's method of moments, which is exact for an incomplete matrix. Each term is floored at
   0, and the variance used is the larger of their sum and the variance of independent wells at
   the add-one rate (hits + 1) / (wells + 2), so an arm with no hit or only hits keeps the
   uncertainty of its well count. Its degrees of freedom are Satterthwaite's over the three terms,
   or wells − 1 when the floor holds. The 95 % interval of a difference is a t interval on the sum
   of the two arms' variances with Welch–Satterthwaite degrees of freedom. Two arms that share
   bottles are positively correlated, so the sum overstates the variance of their difference and
   the interval is conservative. An arm whose measured wells cover fewer than two rows or columns,
   or cannot separate rows from columns, is not estimable.
4. **One step: model minus random.** It passes when the interval over measured wells lies above 0
   and so does the interval of each of four completions of the missing wells (each arm's missing
   wells all misses or all hits). A completion changes the spread as well as the rate, so no single
   fill is the worst for every plate; the report names the worst one. Outcome: `success`, `failure`,
   or `inconclusive` when an arm, or one completion of it, is not estimable.
5. **Reported in every case:** per arm the wells, known, missing and measured wells, hits, rate and
   bounds; the row, column and well terms of each arm's variance with the unbiased value, the
   floor, the value used and the degrees of freedom; the point difference, both intervals and the
   worst fill. Nothing is refitted, re-picked or re-cut after an outcome is seen; a second plate is
   a new decision, sized on the variance terms this one reports.

**Check.** The read refuses a well listed twice in one arm, arms other than `model` and `random`,
an arm with no unlabeled well, a run well without an outcome, an outcome off the plate or for a
well that is not run, two outcomes for one pair, an unknown status, and a measured well whose
product check is not true or false or whose yield is not a number from 0 to 100.

## What the method claims, and what it does not

The claim is narrow: on one laboratory's shelf, under one recipe per class, pairs the model ranks
high work more often than pairs drawn at random. One plate per arm can show only a large
difference, and a `failure` from one plate is not evidence that there is none. A win shows a
better pick on this shelf and under these recipes. It does not show by itself that the model
learned what reacts rather than what chemists choose to publish, and the plate cannot tell those
apart. Nor is it a prediction for substrates no paper describes: a plate bottle may or may not occur
in the literature, and I report how many of them do not.

## References

- Alygizakis, N. et al. *Metabolites* 2022, 12, 199 (doi:10.3390/metabo12030199).
- Beach, C. A. et al. *AIChE J.* 2017 (doi:10.1002/aic.15888).
- Fitzner, M. et al. *Chem. Sci.* 2020, 11, 13085 (doi:10.1039/D0SC04074F).
- Genheden, S. et al. *Mol. Inform.* 2022 (doi:10.1002/minf.202100294).
- Gimadiev, T. et al. *Mol. Inform.* 2021, 40, 2100119.
- Henderson, C. R. *Biometrics* 1953, 9, 226 (method-of-moments variance components).
- IUPAC Gold Book, "carboxylic acids" (doi:10.1351/goldbook.C00852).
- Lin, A. et al. *Mol. Inform.* 2022, 41, 2100138.
- PAYN: "Positivity is All You Need", *J. Am. Chem. Soc.* 2026, 148, 15066
  (doi:10.1021/jacs.6c00127).
- Ruiz-Castillo, P.; Buchwald, S. L. *Chem. Rev.* 2016, 116, 12564.
- Satterthwaite, F. E. *Biometrics Bull.* 1946, 2, 110; Welch, B. L. *Biometrika* 1947, 34, 28.
- Schneider, N.; Stiefl, N.; Landrum, G. A. *J. Chem. Inf. Model.* 2016, 56, 2336.
- Surry, D. S.; Buchwald, S. L. *Chem. Sci.* 2011, 2, 27.
- Valeur, E.; Bradley, M. *Chem. Soc. Rev.* 2009, 38, 606.
- Wigh, D. S. et al. *J. Chem. Inf. Model.* 2024 (doi:10.1021/acs.jcim.4c00292).
