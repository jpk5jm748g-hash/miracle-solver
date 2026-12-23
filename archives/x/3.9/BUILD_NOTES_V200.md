# V200 preservation and build

V199 source archive SHA-256 verified against the prior recorded digest. The cumulative LaTeX changes only cover metadata and the appended input; three pdflatex passes produced 561 A4 portrait pages, with existing pages 2–557 matching 556/556 extracted texts. Pages 558–561 were rendered and inspected; no new overfull hbox was reported for this module. Earlier layout/bookmark warnings are inherited and were not globally corrected.

The independent verification code returned 19,801 PASS checks. This includes exact modular ranks over the prime 1,000,003 for both N=3 and N=4 graph matrices. The independent ZIP-only build status is recorded separately in V200_REPRODUCIBILITY.json. No actual high-order Gibbs integration or transport-limit computation was performed.

## Independent ZIP-only reproduction
Three pdflatex passes from a clean candidate ZIP reproduced 561/561 pages' extracted text and 561 A4 portrait pages. The verification JSON was reproduced byte-for-byte. The final ZIP changes only the reproducibility record, this build record, and their manifest/hash ledgers relative to that candidate. Prior retained entries remain byte-identical.
