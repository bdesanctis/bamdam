# Changelog

## [0.5.1](https://github.com/bdesanctis/bamdam/compare/v0.5.0...v0.5.1) (2026-12-27)


### Bug Fixes

* pin hatchling so the pypi release check passes ([d582309](https://github.com/bdesanctis/bamdam/commit/d58230968b3602c2d530baddc8b31417119eb027))

## [0.5.0](https://github.com/bdesanctis/bamdam/compare/v0.4.3...v0.5.0) (2026-12-27)


### Features

* add --version ([770ff04](https://github.com/bdesanctis/bamdam/commit/770ff04e29f4405aefadb5ee5cd234ff9c64c5bd))


### Bug Fixes

* count the final read in compute and correct PMD column order (fixes [#19](https://github.com/bdesanctis/bamdam/issues/19)) ([e250079](https://github.com/bdesanctis/bamdam/commit/e2500795f6f335f5fff3803ed784d366494e9670))
* duplicate read check for shrink ([31336d0](https://github.com/bdesanctis/bamdam/commit/31336d0f2c936b07928389cffea7bf0395faf8b5))
* exit status, duplicate check, and --version ([39a275d](https://github.com/bdesanctis/bamdam/commit/39a275dc9b750c0b9af00aaa7d3b573358954369))
* exit with status 1 ([0fbb02d](https://github.com/bdesanctis/bamdam/commit/0fbb02dcc70cfc6555c700f258e1b9a7841ee85b))


### Performance Improvements

* set lookups for the exclude list and goodnodes ([6737daf](https://github.com/bdesanctis/bamdam/commit/6737daf90b689c01eeab14e2f1000d5d40249bec))
* set lookups for the exclude list and goodnodes ([455a4a8](https://github.com/bdesanctis/bamdam/commit/455a4a81d1c07704b79c2a7b16143529f6496105))

## [0.4.3](https://github.com/bdesanctis/bamdam/compare/v0.4.2...v0.4.3) (2026-01-02)


### Bug Fixes

* fixed bug in extract only_top_alignment causing output bam contig names to be sometimes incorrectly relinked to the smaller header ([de3d25e](https://github.com/bdesanctis/bamdam/commit/de3d25e1d83c3925eb2269559b32f3d8efcb0d57))

## [0.4.2](https://github.com/bdesanctis/bamdam/compare/v0.4.1...v0.4.2) (2025-11-18)


### Dependencies

* update pysam ([909ad08](https://github.com/bdesanctis/bamdam/commit/909ad088a52716215d5293abd7c932a665286453))


### Miscellaneous Chores

* release 0.4.2 ([ebae992](https://github.com/bdesanctis/bamdam/commit/ebae9926ce9725ba849b937079aea980aca3f838))

## [0.4.1](https://github.com/bdesanctis/bamdam/compare/v0.4.0...v0.4.1) (2025-11-18)


### Dependencies

* update pysam ([71e5923](https://github.com/bdesanctis/bamdam/commit/71e5923a47a6d26e1c95acefd027e0fbd510693c))

## [0.4.0](https://github.com/bdesanctis/bamdam/compare/v0.3.0...v0.4.0) (2025-11-18)


### Dependencies

* remove pysam from both dev and main deps ([ebaf991](https://github.com/bdesanctis/bamdam/commit/ebaf991962b95507a9bf4aefbab54ff56e8eb2b9))


### Miscellaneous Chores

* release 0.4.0 ([5f9ec9e](https://github.com/bdesanctis/bamdam/commit/5f9ec9ed073923ad9f7c9c7067c49f09c6d1b9a0))

## [0.3.0](https://github.com/bdesanctis/bamdam/compare/v0.2.2...v0.3.0) (2025-09-25)


### Features

* many small additions and fixes ([37a99d4](https://github.com/bdesanctis/bamdam/commit/37a99d4e942bd1e9fbd20f10b244fe92b28a183e))


### Bug Fixes

* correct shrink test arguments ([0d37984](https://github.com/bdesanctis/bamdam/commit/0d37984ca7f4670bbd1db7509eccbec79e7b5a8f))
* modularization bug fix ([ea8e551](https://github.com/bdesanctis/bamdam/commit/ea8e5516bcbb9326c23381001c3e68cd07f5a9e9))
* shrink test attributes ([0d6f40a](https://github.com/bdesanctis/bamdam/commit/0d6f40afd352ee7a7a128196c9e89d610257a652))
* small bug in combine input arguments ([7e972fc](https://github.com/bdesanctis/bamdam/commit/7e972fc0e72cf3d2c30ed891cd0485783ecf71a1))

## [0.2.2](https://github.com/bdesanctis/bamdam/compare/v0.2.1...v0.2.2) (2025-07-09)


### Bug Fixes

* modularization bug fix ([ea8e551](https://github.com/bdesanctis/bamdam/commit/ea8e5516bcbb9326c23381001c3e68cd07f5a9e9))

## [0.2.1](https://github.com/bdesanctis/bamdam/compare/v0.2.0...v0.2.1) (2025-07-03)


### Bug Fixes

* update imports and tests ([2d4ed29](https://github.com/bdesanctis/bamdam/commit/2d4ed299247211bbda4f90cc77e4173358a594c6))


### Documentation

* update changelog ([3706cd1](https://github.com/bdesanctis/bamdam/commit/3706cd170ea6a6d1a78cb7478e493a4f29de3c47))

## [0.2.0](https://github.com/bdesanctis/bamdam/compare/v0.1.2...v0.2.0) (2025-06-11)


### Features

* add threading option for shrink ([15e05c6](https://github.com/bdesanctis/bamdam/commit/15e05c6))
* optimize compute by using lru cache and reduce string ops ([e0c3a08](https://github.com/bdesanctis/bamdam/commit/e0c3a08))


### Bug Fixes

* update tests ([353546e](https://github.com/bdesanctis/bamdam/commit/353546e))


### Miscellaneous Chores

* release 0.2.0 ([1b20f30](https://github.com/bdesanctis/bamdam/commit/1b20f30f0d7c29bd4ba085851d96cbd9b7110897))

## [0.1.2](https://github.com/bdesanctis/bamdam/compare/v0.1.1...v0.1.2) (2025-06-03)


### Bug Fixes

* added GC content and more averaging to the combine function, fixed ^Ms at ends of tsv file lines, added an empty lca error catch ([00c492c](https://github.com/bdesanctis/bamdam/commit/00c492c844d3aa78e5f7552ab28334b03c9adc9d))


### Documentation

* update install, add workflow img ([f231807](https://github.com/bdesanctis/bamdam/commit/f231807ffedd807d1e4e619a21ef6843b14c3d93))

## [0.1.1](https://github.com/bdesanctis/bamdam/compare/v0.1.0...v0.1.1) (2025-04-07)


### Bug Fixes

* rename release workflow file ([f7790e5](https://github.com/bdesanctis/bamdam/commit/f7790e565bba3940f6fc3d6834685bf4b87a3273))

## 0.1.0 (2025-04-07)


### Miscellaneous Chores

* release 0.1.0 ([f21226a](https://github.com/bdesanctis/bamdam/commit/f21226a36e5aa53ac349a701994ab2002f64abd8))
