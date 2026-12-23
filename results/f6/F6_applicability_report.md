```
F6 applicability domain -- corrected (circularity removed)
====================================================================

WHAT WAS WRONG
  qsar_all_predictions.csv compared every molecule to the FULL training set,
  so the 577 training molecules were compared against themselves.
  max_tanimoto_train == 1.000 for all 577; in_domain therefore True by
  construction. The old summary numbers were:
    training set in domain : 95.0% (548/577)  <- tautology
    42 candidates in domain: 100.0% (42/42)   <- 38 of them are training molecules
    whole table in domain  : 93.3% (673/721)

THE ONLY COHORT THAT SUPPORTS AN EXTRAPOLATION CLAIM
  The 144 scaffold-split test molecules: zero scaffold overlap with train,
  so their nearest neighbour is never themselves.
    n = 144 | nearest-neighbour Tanimoto to train: median 0.694 (range 0.188-0.889)
    the domain rule has two arms; report them separately, because pooling them
    hides which one is doing the rejecting:
      Tanimoto > 0.35 alone          : 97.2%
      leverage <= train p95 alone    : 86.8%
      both (the rule actually used)  : 86.8%
    so the excluded molecules are rejected on DESCRIPTOR-SPACE leverage, not on
    chemical dissimilarity: they are close analogues sitting at the edge of the
    descriptor distribution.
    cross-tab of the two arms (n=144):
      Tanimoto pass, leverage fail : 15   <- the arm that actually rejects
      Tanimoto fail, leverage pass : 0
      Tanimoto fail, leverage fail : 4
      pass both                    : 125
    => the similarity criterion adds nothing on top of leverage here; the
    reported coverage is effectively a statement about the DESCRIPTOR space.
    Write it as such, or a reviewer will read 'Tanimoto > 0.35 and leverage'
    and assume chemical dissimilarity drove the exclusions.
    sensitivity to the similarity cutoff (both arms applied):
      Tanimoto > 0.35 -> 86.8%
      Tanimoto > 0.40 -> 86.1%
      Tanimoto > 0.50 -> 85.4%
      Tanimoto > 0.60 -> 71.5%

THE 42 CANDIDATES, SPLIT BY PROVENANCE
  held-out (n=4): nearest-neighbour Tanimoto median 0.726 (0.649-0.796), in domain 100.0%
  in-sample (n=38): leave-one-out Tanimoto to the other 576 train molecules,
                    median 0.750 (0.459-1.000); NOT an extrapolation cohort.

A SECOND, SMALLER ISSUE: THE FINGERPRINT CANNOT SEE CHIRALITY
  Morgan(r=2, 1024 bits) is built with useChirality=False, so stereoisomers
  hash to the same bits. Across the 721 molecules there are 10 groups of two
  compounds with identical fingerprints; 9 of them are enantiomers or
  diastereomers and one is a C12/C16 alkyl-chain homologue. 9 of the 10 groups
  are resolved once chirality is switched on. Critically, 0 groups straddle the
  train/test boundary, so no held-out molecule has a stereoisomer in train.
  Repeating the whole analysis with includeChirality=True:
    test-set median similarity  0.694 -> 0.694 (max shift 0.0771)
    test-set coverage            86.8% -> 86.8%  (unchanged: leverage, not
    similarity, is the binding constraint)
    in-sample candidate LOO      median 0.750 -> 0.752 (max 1.000 -> 0.893)
  The one candidate that scored 1.000 drops once chirality is represented.
  No conclusion changes, but the manuscript should state that similarity was
  computed on a chirality-blind fingerprint and that the split is nonetheless
  stereochemically clean.

WHAT CAN AND CANNOT BE WRITTEN
  CAN    'Of 144 scaffold-disjoint test molecules, 97% have a training
          neighbour above Tanimoto 0.35, and 87% also fall inside the
          descriptor-space leverage envelope of the training set.'
  CAN    'Four of the 42 prioritised compounds are held-out molecules; their
          nearest-neighbour similarity to train is 0.65-0.80.'
  CANNOT '42/42 candidates are inside the applicability domain' -- 38 of the 42
          are training molecules, and their predictions are in-sample fits.
  CANNOT quote a training-set coverage figure as evidence of generalisation.
  CANNOT describe the domain as a chemical-similarity filter: on this test set
          the similarity arm rejected no molecule that leverage had not already
          rejected, so the number is a descriptor-space statement.

  NOTE the 4 held-out candidates sit at Tanimoto 0.65-0.80 to train, i.e. at or
  above the test-set median of 0.694 -- they are not remote extrapolations either.
```
