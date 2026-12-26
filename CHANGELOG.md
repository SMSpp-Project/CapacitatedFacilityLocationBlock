# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- the 71 instances of Holmberg, Ronnqvist and Yuan in `data/txt/Holmberg`,
  in the facility-oriented, demands-last format of the Yang ones, from the
  site of the OR group of Brescia; the data go out as version 2026-11-23

### Changed

- with no Configuration, `CapacitatedFacilityLocationBlock::is_feasible()`
  checks the Constraint up to the relative violation `Block::DefaultFeasTol`,
  as the core asks, instead of 1e-10

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

- the batteries and the scripts that write the data are run by the `bash`
  that `SMSpp_BASH` finds, with the testers named by `$<TARGET_FILE>`, on
  every system

### Fixed

- a change of the weights of the `Block` [see
  `Block::set_objective_weight()`] is passed on, in every formulation, as
  one that changes no data: its `BlockWeightMod` reached `add_Modification()`
  as an abstract `Modification`, which threw as not supported (e.g., when
  `TwoStageStochasticBlock::deserialize()` gave each scenario its
  probability); the unit test changes the weights in the natural, knapsack
  and Benders friendly formulations

- `CapacitatedFacilityLocationBlock` keeps in view
  `Block::load( const std::string & , char )`, which its `load()` from
  memory hid

- the "copy" R3 Block of `get_R3_Block()` has the maximum number of open
  facilities of the original, which it lost, so that a bound or a solution
  of it was not one of the original; the change of it is mapped forward,
  and so is the re-loading of the Block with the maximum number and the
  unsplittability, which were dropped as well

- the "knapsack formulation" constructs the row of the maximum number of
  open facilities (bit 3 of the static constraints Configuration), on the
  facility item of each `BinaryKnapsackBlock`, as the natural and the
  "Benders friendly" ones do; with no maximum, the right-hand side of the
  row is the number of facilities instead of `iInf`, which spoiled the
  accuracy of a Lagrangian dual that relaxes the row

- in the "knapsack formulation" each `BinaryKnapsackBlock` sub-Block is
  always told that someone listens, also after the last `Solver` is
  un-registered, and `concerned_by()` says that the
  `CapacitatedFacilityLocationBlock` reads the physical Modification, so
  that a change made on it with the default `eNoBlck`
  (e.g., by `chg_profit()`) reaches the data of the
  `CapacitatedFacilityLocationBlock` even with no `Solver` attached, where
  it was left behind

- `chg_max_facilities()` throws with the name of the method, and changes
  the row of the maximum number of open facilities with `eNoBlck` in place
  of `eModBlck`, which the "knapsack formulation" refused as an abstract
  change of the root
- `map_forward_Modification()` to the "flow relaxation" R3 Block returns
  true for the change of the splittability and of the maximum number of
  facilities, which leave that R3 Block as it is, rather than false, which
  said that they were not mapped

## [0.6.0] - 2026-11-16

### Changed

- the row of the maximum number of facilities ("maxF") is asked for by the
  fourth bit (8) of the static constraints Configuration, in the natural and
  in the "Benders friendly" formulation, rather than by the third (4), which
  also asks for the group of the strong linking constraints, so that either
  could not be had without the other, which is wrong for an instance with a
  maximum number of facilities; the strong group keeps the third bit, as the
  configuration files read it, and the default is 15, everything, as
  before. The comment of `generate_abstract_constraints()` gives the default
  15, rather than 3, and the size of the "sat" group of the knapsack
  formulation as `f_n_customers`

### Fixed

- `cfl2nc4` uses `smspp_terminate()` of the core, with which it aborts with a
  message when `std::terminate()` is called with no exception, e.g., by the
  destructor of a `std::thread` that can still be joined, where rethrowing
  the null exception crashed

- the installed module `smspp.capacitatedfacilitylocationblock` could not be
  imported, since its package gave the interface of the module the target of
  the library by its name in the build tree, which an installed package does
  not have

- `map_forward_solution()` to the "flow relaxation" R3 Block took the first
  arc to write as `f_n_facilities` when the facilities were asked for and as
  0 otherwise, the reverse of `map_back_solution()`: with both y and x it
  wrote past the end of the vector of the flows, with y alone in an empty
  one, and with x alone it put the transportation flows on the arcs of the
  facilities

- the knapsack sub-Block constructed while a Solver was registered to the
  Block (by generating the knapsack formulation, or by loading an instance
  in it) did not know that someone listens, and their Modification were
  lost: they are told when constructed

- the MCFBlock R3Block is the continuous relaxation also when a fixed cost
  is negative or a facility is fixed-open, whose fixed cost is paid
  whatever the flow: it has one node more, of deficit the number of the
  facilities, and one arc into it from the super-source for each facility,
  of capacity 1, which costs that fixed cost when it is paid whatever the
  flow and 0 otherwise, while the arc of such a facility from the
  super-source costs 0; before, it cost the fixed cost over the capacity
  as for the others, and the R3Block lost the gain of a negative fixed cost
  and the cost of a fixed-open facility. The changes of the fixed costs,
  of the capacities and of the state of the facilities keep these costs
  up to date, and the fix_open Modification is now mapped, rather than
  throwing; the solution maps back a facility whose fixed cost is paid
  whatever the flow as open

- `fix_open_facilities( range )` in the knapsack formulation left
  `f_mod_skip` true, so that the Modification of the sub-Block that
  followed were ignored

## [0.5.0] - 2026-11-03

### Added

- the tester checks what each physical Modification says it changes
  (`changes()`) against what the change does to the model, written down in
  the tester, for every type of `CapacitatedFacilityLocationBlockMod`

- the makefiles build the C++20 module
  `smspp.capacitatedfacilitylocationblock` when `SMSppMOD` is not empty
  (e.g., `make SMSppMOD=1`), with clang++ 16 or later [see
  `lib/makefile-mod` of SMS++]

- the unit test of the module, in `test/`, which checks `is_feasible()` on a
  point set by hand in the natural, knapsack and "Benders friendly"
  formulations, with rows violated and relaxed, both tolerances and the
  maximum number of open facilities, and runs in the CI of the module

- the C++20 module `smspp.capacitatedfacilitylocationblock`
  (`src/CapacitatedFacilityLocationBlock.cppm`), which exports every name
  that the headers declare at namespace scope and re-exports
  `smspp.binaryknapsackblock` and `smspp.mcfblock`, so that a source file
  can write `import smspp.capacitatedfacilitylocationblock;` in place of the
  `#include` of the headers; it is built with the CMake option
  `SMSpp_BUILD_MODULE`, as the target
  `SMS++::CapacitatedFacilityLocationBlock_module`

### Changed

- the README leaves the channels that distribute SMS++ to the
  installation guide of the wiki (Installing-SMS++), keeping the names
  of the packages of the module

- the Modification of the module say what they change to the constructor
  of `Modification`, since `changes()` is no longer virtual and returns
  that value, which whoever forwards them can refine with `set_changes()`

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

- the licence is the GNU Lesser General Public License version 3.0

- the instances of `data/` are downloaded and extracted by the targets
  `download_cfl_<fmt>` and `extract_cfl_<fmt>`, written as in every module
  that keeps its instances in the Package Registry, and the marker of the
  extraction carries the format in its name, so that a tree extracted
  before extracts once more; `run_cfl2nc4` builds `extract_cfl_txt` first

### Removed

- the forms of `chg_facility_costs()`, `chg_transportation_costs()`,
  `chg_facility_capacities()` and `chg_customer_demands()` taking an
  iterator, and their registration in the methods factory, which has only
  the span forms; the module passes spans to them and to the setters of
  `BinaryKnapsackBlock` and `MCFBlock`

### Fixed

- on Windows, the executables that copy their DLLs next to themselves
  are linked one at a time (a job pool of Ninja), since two copies of the
  same DLL into one directory collided (e.g., with the clang++ of MSYS2)

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- the makefiles of the tests and of the tools build also with g++: they
  take the option that stops at the first error and the one of the
  debugging information, which clang++ and g++ spell differently
  (`-ferror-limit=1` and `-glldb` against `-fmax-errors=1` and `-ggdb`),
  from `SMSppSWERR` and `SMSppSWDBG` of `lib/makefile-OS` of SMS++

- `is_feasible()` with the abstract representation checks the rows with the
  static `RowConstraint::is_feasible()` of the core, as the other Blocks do:
  a relaxed row is skipped, a row that cannot be `compute()`-d makes the
  point infeasible, and the knapsack rows of the knapsack formulation are
  checked with the tolerance as well, no longer exactly; the tolerance may be
  a `SimpleConfiguration< std::pair< double , int > >` saying whether it is
  relative or absolute, a Configuration of another type falls back on the
  one of the `BlockConfig`, and the maximum number of open facilities is
  checked as well, on its row if it has been built and on the data if not;
  `customer_feasible()` and `facility_feasible()` take whether the tolerance
  is relative as a third parameter, `true` by default

- in the "Benders friendly" formulation, which has no transportation
  Variable, `is_feasible()` read them out of a sub-Block that is not there:
  it now checks y and v, the bound on v and the Benders cuts with the
  abstract representation, and that the open capacity covers the total
  demand out of the data, which is what `customer_feasible()` and
  `facility_feasible()` check there too; `get_x()` returns `nullptr`, the
  getters and setters of the transportation solution throw, and
  `get_Solution()` gives a Solution that holds y alone

- `CapacitatedFacilityLocationSolution::read()` sized the transportation part
  when it meant the design one

- in the flow formulation X is the amount of demand served, and the physical
  check of the customer satisfaction and capacity constraints read it as the
  fraction of it

## [0.4.0] - 2026-10-09

### Added

- `set_structure()`: a structure Configuration that asks for the knapsack
  formulation constructs the `BinaryKnapsackBlock` of the facilities when
  the `BlockConfig` is applied, before any abstract representation, so that
  whoever reads the tree of sub-Block sees them, e.g., a
  `LagrangianDualSolver` that decomposes the Block recursively; the
  knapsacks are loaded again when the abstract representation is generated
  if the data have changed since, and `load()` keeps the structure

- in the knapsack formulation the Block has an `FRealObjective` of its own,
  with no Variable, besides those of the knapsacks, so that it can be the
  Block of a `LagBFunction`, e.g., as the scenario of a
  `TwoStageStochasticBlock` decomposed by a `LagrangianDualSolver`

### Changed

- the data archive is downloaded by version: `DATA_VERSION` in CMakeLists.txt
  names the version of the Package Registry to read, and the archive and the
  marker of its extraction carry it in their name, so that a tree holding
  an older extraction (the cache of the CI, or a clone extracted before)
  downloads and extracts again instead of running on the old data;
  data/upload-txt publishes the archive under that version

- the makefile asks for `-O3 -DNDEBUG` and nothing else, the macro of the
  patch for `boost::any` on macOS having no reason to be there since there is
  no `boost::any` left in the core

- whoever links the module keeps it: the classes of a module register
  themselves in the factory from a static initialiser, and a linker that
  drops what looks unused takes the registration away with it, so the target
  now tells whoever links it to keep the symbol that forces the module in,
  and on ELF, where naming the symbol is not enough, the library as a whole

- `chg_facility_costs()`, `chg_transportation_costs()`,
  `chg_facility_capacities()` and `chg_customer_demands()` take their data
  as a `std::span< const double >`, whose length they check against the
  Range or the Subset instead of reading past the end, and are registered in
  the methods factory in that form too; the forms taking an iterator stay,
  and defer to the span ones. What they pass on to the BinaryKnapsackBlock
  and the MCFBlock inside is a span as well

### Fixed

- the `BinaryKnapsackBlock` of the knapsack formulation constructed while the
  Block is locked (the formulation is chosen when the abstract
  representation is generated, typically by a `MILPSolver` that holds the
  lock) share the lock of the Block, whose `unlock()` threw "invalid owner"
  on them

- fixing or unfixing the item of a customer in a `BinaryKnapsackBlock` of the
  knapsack formulation (as a Branch-and-Bound does) is accepted, the
  assignment Variable being those of the knapsack; only the facility item
  was, the others threw "unsupported variable fixing"

- the data archive is extracted by `cmake -E tar`, which also works with the
  tar of macOS, where the option `--warning=no-unknown-keyword` of GNU tar
  stopped the build

- on macOS a program linking the module lost the classes the module
  registers in the factories when the linker dropped the library, as it
  does under `-dead_strip_dylibs`, which conda sets: the target now asks the
  linker for the symbol that forces the module in (`-u`), which ld64,
  unlike the ELF linker, counts as a use of the library

- the step that fetches the data archive of this module says what went wrong
  when it goes wrong: the download is checked, an archive that did not arrive
  is removed instead of being left on disk for the build to take for the real
  one, and the message names the URL. A server that answers with an error page
  used to leave a file of a few bytes there, which made the next build fail
  while extracting it, with the message of `tar` and no mention of the
  download

- a facility fixed open or closed in the data (`FacilityFix`) fixes, in
  the knapsack formulation, the opening of the facility, i.e., the last item
  of its knapsack, instead of the item with the index of the facility,
  i.e., the assignment of a customer

- `close_facilities()`, in both its forms, counted the facilities that were
  already fixed where it acts on the free ones, so that it returned without
  doing anything whenever all of them were free, the state every instance
  starts in

- the Subset form of `"CapacitatedFacilityLocationBlock::close_facilities"`
  was registered in the methods factory on `open_facilities()`, so that
  closing facilities by name opened them

- the Subset form of `chg_transportation_costs()` was not registered in the
  methods factory, while the documentation said it was

## [0.3.0] - 2026-09-12

### Added

- the two "Benders friendly" formulations of the problem, one with slack arcs
  and one with feasibility cuts

### Changed

- the converter of the text instances to netCDF is `cfl2nc4`, rather than
  `txt2nc4`

- the Solution versions of `is_feasible()` and `is_optimal()` are
  `is_sol_feasible()` and `is_sol_optimal()`, as in the core

- the version of the module is the git tag of its repository, or the
  VERSION.txt of a release tarball, and the shared library carries it: its
  SONAME is major.minor while the major is 0, and it is installed with an
  RPATH relative to itself, so that an installed tree keeps working wherever
  it is moved

### Removed

- ScenarioReductionSolver and its tester, superseded by the standalone
  ScenarioReductionSolver module

## [0.2.0] - 2025-12-12

### Added

- tester for ScenarioReductionSolver

- [huge] ScenarioReductionSolver implementing a bunch of
  fast heuristics for the specific version of the problem
  used in scenario reduction applications

- possibility of a constraint on maximum number of facilities
  (for scenario reduction applications)

### Changed

- major data handling upgrade: instances are not included
  in the repo for space/time efficiency but a script to
  download them is provided

- adapted to new standard organization of makefiles

## [0.1.1] - 2024-02-27

### Changed

- makefiles and Cmake files updated to new global SMS++ scheme

- documentation updated accordingly

## [0.1.0] - 2022-06-28

### Added

- First test release.

[Unreleased]: https://gitlab.com/smspp/capacitatedfacilitylocationblock/-/compare/0.6.0...develop
[0.6.0]: https://gitlab.com/smspp/capacitatedfacilitylocationblock/-/compare/0.5.0...0.6.0
[0.5.0]: https://gitlab.com/smspp/capacitatedfacilitylocationblock/-/compare/0.4.0...0.5.0
[0.4.0]: https://gitlab.com/smspp/capacitatedfacilitylocationblock/-/compare/0.3.0...0.4.0
[0.3.0]: https://gitlab.com/smspp/capacitatedfacilitylocationblock/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/capacitatedfacilitylocationblock/-/compare/0.1.1...0.2.0
[0.1.1]: https://gitlab.com/smspp/capacitatedfacilitylocationblock/-/compare/0.1.0...0.1.1
[0.1.0]: https://gitlab.com/smspp/capacitatedfacilitylocationblock/-/tags/0.1.0
