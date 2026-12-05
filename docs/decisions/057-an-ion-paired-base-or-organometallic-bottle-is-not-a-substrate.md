# 057 — An ion-paired base or organometallic bottle is not a substrate

- **Status:** Accepted, 2026-12-05
- **Supersedes:** — · **Superseded by:** —

## Context

The inventory holds strong bases and organometallics as ion pairs: sodium amide, lithium dimethylamide,
LiHMDS, LDA, n-BuLi, the Grignards, sodium cyclopentadienide, KCN, sodium azide. The substrate policy strips
the counter-ion and neutralises the rest. Sodium amide `[Na+].[NH2-]` arrives as `N`. No later stage can tell
that from a bottle of ammonia. A plate frame built from such bottles asks a chemist to weigh out a base as if it
were an amine.

## Decision

1. **A container is refused with reason `anionic_substrate`** when some fragment of its **source** SMILES
   carries a negative formal charge **borne by its carbon and nitrogen atoms in sum**. The test is the sum of
   the formal charges of the C and N atoms of one fragment, and it is refused when that sum is below zero.
2. **The rule runs after `metal_salt`.** A bottle that trips both keeps the reason that names the metal. The 48
   metal salts counted on 2026-12-04 are unchanged.
3. **A charge on oxygen is untouched.** Sodium benzoate still becomes benzoic acid. A carboxylate salt that also
   holds a charge-separated group, `[O-]C(=O)C[N+]#[C-]`, is kept, because its C and N sum to zero. That is the
   sodium salt of a usable acid.
4. **No second rule for covalently drawn bottles** such as `CCCC[Li]` (no charge on any atom). The inventory has
   6 of them and none reaches either frame. CLAUDE.md §8: no branch for a case the data does not have.

## Why this wording

All counts are from today, on 9,635 containers with a SMILES.

| rule | containers refused |
|---|---:|
| any C or N atom with a negative charge | 101 |
| C and N charge summed over a fragment (adopted) | 89 |

The 12 extra are neutral molecules merely drawn with charge separation: tert-butyl isocyanide, TosMIC, the
isocyanoacetates, TMS-azide, TMS-diazomethane, DPPA. They carry no role anyway. Both rules remove the same 5
compounds from the amide frame and the same 0 from BH. The **only** difference is a false reason, a base label on
12 bottles, in the rejected table a chemist reads.

Effect on the plate frames:

| | amide | BH |
|---|---:|---:|
| of the 89, containers that were feeding the frame | 15 | 0 |
| compounds those 15 contributed | 5 | 0 |
| compounds that lose the frame | 0 | 0 |
| frame compounds after the rule | 1,067 | 933 |

The 5 amide compounds are dimethylamine, dicyclohexylamine, HMDS, ammonia and DIPA. **None loses the frame.**
Each still reaches it through an honest bottle: dimethylamine 40 % in water, dicyclohexylamine, HMDS itself,
ammonium fluoride, DIPA. BH is untouched because `bh-mol-v2` already refuses these bottles as
`fragment_ambiguous`.

**What the rule cannot see.** A bottle drawn covalently, `CCCC[Li]`, has no charge on any atom. There are 6 such
containers. None reaches either frame. I record the number so that it can be re-counted if the inventory grows.

**A side effect.** A compound's displayed name now comes from a surviving container, so the ammonia row no
longer shows "Natriumamid".

## Checked by eye

CLAUDE.md §6 asks for a look at the chemistry. `scratch/anion_rule_20261205/refused_amide.png` shows 34
structures, bottle to what it would have become. Two catches:

- benzyl-Pd(PPh3)2Cl would have entered the frame as **triphenylphosphine**;
- tetrabutylammonium azide would have entered as the **tetrabutylammonium cation**.

## Alternatives considered

- **Refuse any C or N atom with a negative charge.** Rejected. It refuses 12 neutral reagents with the wrong
  reason, for no gain in the frame.
- **Require the fragment to be net negative** (`net_charge.py`'s refined rule). Rejected after
  `chem-verifier` raised the carboxylate case: a fragment can be net negative on oxygen and still hold a
  charge-separated C or N, and the sodium salt of isocyanoacetic acid is a good substrate.
- **Add a rule for covalent M-C bonds.** Rejected for now: 6 bottles, none in a frame (above).

## Consequences

- The rule is in `src/platepu/library/inventory.py` (`anionic_substrate`). Its counts do not change a scored
  number, because no compound loses the frame.
- `docs/design/rebuild.md` and `docs/design/modeling.md` were written earlier today and still say the rule is
  "not built" and quote the first count, 101 of 10,212 bottles. Both are out of date on that point. I have not
  edited them.
- Re-count if the inventory export changes.

## Regenerate

    PYTHONPATH=src .venv/bin/python scratch/anion_rule_20261205/net_charge.py   # 101 vs. the net-charge test; 5 compounds, survivors
    PYTHONPATH=src .venv/bin/python scratch/anion_rule_20261205/borne.py        # 89, the 6 covalent bottles, frames
    PYTHONPATH=src .venv/bin/python scratch/anion_rule_20261205/grid.py         # the 34-structure image

The figures above were given to me with the brief and I have not re-run these three scripts while writing.
`net_charge.py` prints the 101 and the survivors; `borne.py` prints the 89, the 15 and the 6.

## References

- `scratch/anion_rule_20261205/net_charge.py`, `borne.py`, `grid.py`, `refused_amide.png`.
- `docs/design/rebuild.md`, library section; ADR 045 (`bh-mol-v2` reads salts); ADR 054.
