## falco 4.0.0 (2026-12-31)

Changes:

* When counting duplicate BED intervals, both ends are used instead of just the
  start of the interval. In v3.2.0 and earlier, for SE BED files only the first
  end was compared to identify duplicates. Now the concept of single-end and
  paired-end is removed from preseq, and assumed to be handled beforehand.
* BAM input can be read using multiple threads.
