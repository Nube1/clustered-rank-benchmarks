# Revision record — v1.5.1

## Changes
- Clarified article scope: mathematical/statistical methodology supported by proofs, enumeration, Monte Carlo checks and a medical worked example. Clinical model development and clinical validation are not study objectives or conditions of completion.
- Expanded 27 references to 52, adding 25 works with verified metadata and relevance documented in new_reference_audit.csv. Added in-text links, not an uncited bibliography. Removed an unverified DOI from the ISTH severity-definition entry (retained verified PMID).
- Added literature on clustered ROC, paired versus clustered inference, permutation exchangeability, simulation design, generalisation under grouping, selection optimism, prediction calibration and reporting, haemophilia laboratory context, variant interpretation, circularity and selective reporting.
- Added aggregate fitted-score decompositions independently computed from the archived source. The held-out four-feature within-residue pair-weighted AUROC is 0.520 (F8) and 0.581 (F9). The point estimates do not claim an improvement over AlphaMissense or a new significance test; no exact historical 17-feature refit is claimed.
- Built a versioned Git-native companion with a real history, tag, portable CLI, dependency pins, GitHub Actions workflow, tests, deterministic regeneration and exclusion of sensitive/raw files.

## Verified locally
- Existing mathematical and cohort aggregate checks and eight added repository tests.
- Full public synthetic simulation rerun: cohorts.json, lda.json, coverage.json, cv.json and leakage.json reproduce the committed aggregate numbers within the numeric comparison contract.
- Mapped source SHA and exact cohort margins verified; fresh fitted descriptive decomposition run on that source. The earlier full permutation/refit audit results are retained, not presented as a new independent full refit run.
- Numerical LaTeX tables regenerated and checked, references cited, main paper and supplementary proofs compiled. Direct package versions pinned in requirements-lock.txt; environment-observed.txt records observed transitive versions (not a cross-platform resolved lock).
- Remote GitHub Actions is configured but has not executed. No remote has been configured and no public release has been made.

## Outstanding before journal submission
- Author approval and declaration confirmations remain editor-only.
- Original CDC extraction, version and score-provenance audit; training-set overlap, access/licensing confirmation for matched rows. The 17-feature matrix and its exact nested-fit provenance are unavailable.
- Clinical model development and clinical validation are outside the remit of the article. The benchmark provenance audit qualifies interpretation of the worked example; it does not alter the mathematical proofs.

## Version 1.6.0
Mathematical revision; detailed accountability in review_response.md.
The new inferential results qualify the nominal F8/F9 findings.
The frozen archive's normalized-label and score joins reproduce all
855/386 rows; original raw CDC extraction and score training independence
are still unresolved. No clinical validation is a study objective.

## Version 1.7.0
The full finite-sample distribution of the restricted maximum, under a global
and an exact-size label margin, together with the proofs and checks listed in
review_response.md. New files: `reviewer_code/exact_distribution.py`,
`reviewer_code/test_exact_distribution.py`,
`reviewer_code/results/identification.json`,
`paper/exact_law_sections.tex`, `paper/identification_table.tex`.

Two corrections of substance were made during this revision, both against
earlier drafting rather than against v1.6.0 results. The equivalence of the
nonsingleton and full tests under exact-size margins holds for the normalised
laws, not for the integer polynomials, which differ by the singleton
labelling multiplicity; and the identified prevalence dispersion must be
reported through the law of total variance, because pooling factorial moments
across size strata attributes the size-prevalence trend to residue-level
heterogeneity. No v1.6.0 number changed.

## Version 1.8.0
Response to three critique passes of the mathematical supplement. Corrected: the
bivariate within-cluster exponent (now built from the integer doubled numerator
with `lambda = lcm{2 w_r}`), the moment hypothesis of the plug-in identity, the
proof that size-m clusters identify the first m moments, and the
uniform-integrability step of the equal-size asymptotic. Added: closed-form
conditional correlations `(1-c)/(2-c)` and `-c/(2-c)` for the apparent-AUROC
variance, verified against simulation to 1.4%; the proposition that the
randomisation null equals the constant-prevalence null given the total; the
count-dispersion identity linking the excess to the factorial-moment estimand;
and a notation section making the supplement self-contained.

The critique's proposed counterexample to the simple bound's attainment
characterisation does not hold, and the statement stands with its reasoning now
explicit. Its findings about truncation describe a partial copy of the document,
not the delivered one. No earlier numerical result changed.

## Version 1.8.1
Three clarifications to the methodology manuscript, prompted by a second pass of
the supplement critique: the deficit formula behind Proposition 2's equality
condition, with the equal-proportion case spelled out; what "recovered" means for
the matched substitution table, with a pointer to Table 1 for the dimensions; and
an explicit statement that Theorem 2's expectation and its variance are exact for
the known-covariance mean-difference rule and for no other.

Of the seven gaps listed, four described a copy of the methodology PDF truncated
at page 8 rather than the supplement, one was incorrect (Proposition 2's equality
condition holds; verified on 53,991 configurations), one was a scope statement
rather than a gap, and one was addressed as above. No mathematical result changed.

## Version 1.8.2
Proposition 5 now says what `p` is: the common latent prevalence of the model, a
parameter and not an observable, and not `K/N`; and that the conditional law's
independence of `p` means nothing has to be estimated, the common-prevalence
assumption being a modelling statement rather than a consequence of
exchangeability.

The reported singleton-formula typo is not in the document: the source carries
`\binom S2` at both occurrences and the PDF typesets it correctly. It is a
text-extraction artefact, as is the truncation reported in three successive
review passes at pages 8, 7 and 1 of documents that are 19 and 23 pages long. A
reviewer pack of split PDFs and complete plain-text renderings accompanies this
version. No mathematical result changed.

## Version 1.8.3
Corrected the worked covariance of the two within-cluster statistics. The
supplement described a configuration with distinct scores but reported the value
`1/20`, which belongs to a configuration with one tied pair in each size-three
cluster; the distinct-score configuration gives `11/180`. The description had
dropped the tie pattern when the example was written up from the cell that
computed it. The text now states the distinct-score configuration, derives
`11/180` from the per-cluster laws, and records that the value depends on the tie
pattern as well as the class counts. Both configurations are pinned by tests.
Found by review; it was the only discrepancy across 42 pages.

## Version 1.9.0
Every proof in the mathematical supplement expanded to show its full working.
New files paper/proofs_attainment.tex, paper/proofs_moments.tex and
paper/proofs_inequalities.tex replace the running prose of the corresponding
sections with stated results and complete proofs; the asymptotic, Gaussian and
validation-null sections were expanded in place. The supplement grows from 23 to
30 pages. A notation clash is resolved: a cluster-level score being quantified
over is now called g, since s is the second cluster index in sums over pairs.
No mathematical result and no number changed.

## Version 1.9.1
AI-writing audit of both documents against the WikiProject AI Cleanup field
guide. Zero hits for significance or legacy puffery, vague attribution and the
"faces challenges" formula. Two edits: "additionally" removed from the
verification protocol, and a stale "covariance 1/20" in the Section 1 roadmap
corrected to 11/180, a leftover the v1.8.3 fix had missed. Flagged participle
clauses were inspected and kept: all carry mathematical content. Word versions
of both documents added, with native OMML equations and cross-references
resolved from the .aux files. No mathematical result changed.

## Version 1.9.2
A gap review of the v1.9.1 supplement, made from extracted text of the two PDFs,
listed about forty items. Each was checked against the full manuscript, the LaTeX
source and the code. Most arose because the reviewer saw one page of the
manuscript and no tables. The rest were real and are corrected here. Reading the
source for those also turned up four numerical statements that were wrong and
that the review had not listed. `review_response.md` section 12 gives the item by
item account.

Corrections of substance:
- The supplement called the exact maximum "Proposition 1 of the manuscript". It
  is Proposition 3 there. Proposition 1 is the within-cluster degeneracy.
- The number of pairs of edges at the F8 histogram is about 1.8e10, not 3.5e10.
- The number of size patterns in the variance grouping is at most 203
  (21 + 56 + 126), not 126.
- The number of occupancy tables is about 2.8e19 at F8 and 5.7e15 at F9. The
  text said both exceed 1e18. The manuscript now says "more than 1e15".
- The supplement described a recurrence with state (size total, positive total,
  contrast) and a state space of order N^3 K. That state does not determine which
  clusters remain to be placed, so it cannot enumerate tables. The text now
  states the increment for one table, says what a correct recurrence would have
  to carry, gives the resulting state counts, and says that the implementation
  enumerates tables directly.
- "Neither set is a relaxation of the other" was wrong: the exact-size tables are
  a subset of the global tables, and the exact-size law is the global law given
  the stratum totals.

New results, each proved in the supplement and tested:
- Exact mean and variance of the restricted maximum under exact-size margins
  (`exact_moments` in `reviewer_code/exact_distribution.py`). At the reported
  histograms the exact-size means are 0.9459739996 (F8) and 0.9111117247 (F9) and
  the standard deviations 0.00514673 and 0.01094833. The Monte Carlo means in
  Table S9 lie within half a Monte Carlo standard error of these.
- The exact-size null is the model-based null of independent labels whose
  prevalence depends on cluster size only, given the stratum totals.
- The diagonal terms are 3.0% (F8) and 4.8% (F9) of the exact global variance,
  which quantifies the caution that edges are not independent.

Proofs and notation completed: the bound that makes Corollary 5 valid, a direct
construction in Theorem 4, the tie argument in the sweep, the multiplicity in
Corollary 15, formal definitions of the stratum totals K_m and of the split of D
into singleton and nonsingleton parts, and a symbol list that names the five
letters used with two meanings. The power paragraph moved from the Gaussian
variance section to the exact-law section, where its machinery is defined.

Numbering: the supplement gains one proposition after Corollary 15, so later
results move up by one (the two-nulls proposition is now 17), and equation
numbers shift. Table numbers S1 to S14 are unchanged.

`test_exact_distribution.py` now runs 25 tests. The new ones compare the exact
moments with full enumeration on 464 global and 1,471 exact-size designs, as
fractions, and fix every count quoted above.

## Version 1.9.3
The complete second gap list arrived after 1.9.2; the first copy had been cut
off part way. Its further items were checked in the same way. Most again
describe material that is in the documents but was not in the reviewer's copy:
the identification results of Section 6, the Gaussian sections, the sharper
bound, the exact within-cluster test, the verification section and every table.
One item was a misreading of extracted text: the supplement says the two
statistics lie in the closed interval from 0 to 1, not a half-open one.

Changes made:
- The size-by-count tables for F8 and F9 are printed in Section 1 of the
  supplement, with the observed contrast and maximum they give, so the worked
  values can be recomputed from the supplement alone. They are the committed
  aggregate profiles and carry no residue identity.
- Section 1 says that the restricted maximum bounds cluster-level scores only,
  and that an item-varying score can exceed it.
- A paragraph on degenerate cases: one cluster, an absent size, no singletons,
  all singletons.
- Theorem 4: the three cases of the tie-aware comparison are written out, and
  Step 4 cites the two lemmas it uses by name.
- Corollary 15 covers the case with no nonsingleton clusters.
- The text says that the number of tables left after the margin constraint has
  not been counted, and that the cap applies to the count before it.

`test_exact_distribution.py` now runs 26 tests. The new one checks that the
printed tables equal the committed profiles and reproduce the observed values.

## Version 1.9.4
A further review, of the 1.9.3 supplement, raised twenty points. Its headline
finding was that the F9 row for size six in the printed table is inconsistent.
It is not: the source and the PDF give one residue of size six with three severe
substitutions, which matches its row totals. The reviewer's extracted text had
dropped a cell. To make the table safe against that, every row now has nine
entries, with a dot where the count cannot occur, and the test reads the table
from the LaTeX source and checks each row against its own totals.

Other changes, all wording:
- Proposition 6 is restated so that the equality is plainly between the bound
  and the restricted maximum, not for an arbitrary score.
- The stratified permutation is described in full, with the reason it is
  uniform over the assignments that keep every stratum total.
- A counterexample shows that no bound of the kind in Proposition 8 holds for
  the equal-cluster average.
- "From these tables alone" now names the sweep or the definition as the
  calculation.
- The symbol list says that the capital letter is the random count and the
  lower-case letter its observed value.
- Remark 7 and the matching sentence in the manuscript no longer say that a
  tied pair "forfeits its whole contribution"; they say it adds its full
  cross-product to the deficit.

## Version 1.9.5
The authors asked for a more modest tone in both documents and for every
reference to appear in the text. No number, proof or test changed.

- The abstract and introduction say what is given and for which designs. The
  abstract now says that the null distribution can be enumerated only for small
  designs.
- The manuscript's reporting section is written as suggestions and retitled.
  The discussion states each limitation.
- Sentences that corrected a view nobody had stated ("X, not Y") are rewritten
  as plain statements. Several strong phrasings in the supplement are reworded.
- Figures 3 and 4 and manuscript Tables 3 and 4 are now referred to in the
  text. Manuscript Tables 2 and 3 changed places so that tables are cited in
  number order.
- The manuscript cites supplementary tables by number. Section 15 of the
  supplement describes each of its fourteen tables.
- Five table captions and three figure captions no longer say "new",
  "original" or "post-review".
- All 55 references were already cited in order; none was added or removed.

## Version 1.9.6
- The manuscript's data and code statement gives the repository address.
- The section "AI use disclosure" is replaced by "Use of AI tools", in the
  authors' wording.
- No number, proof, table or test changed.

## Version 1.9.7
- The journal reviews double anonymised, so the repository address moves from
  the manuscript to the title page. The data and code statement says that the
  address is on the title page and that reviewers can obtain it from the editor.
- No number, proof, table or test changed.
