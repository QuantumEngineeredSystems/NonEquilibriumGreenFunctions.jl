window.BENCHMARK_DATA = {
  "lastUpdate": 1798650420793,
  "repoUrl": "https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl",
  "entries": {
    "Benchmark Results": [
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "id": "5765d4adcb99ca980113a314f1ad143a2e25c5a9",
          "message": "Initial Phase 1 base implementation and repository infrastructure",
          "timestamp": "2026-12-29T17:44:24Z",
          "url": "https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/commit/5765d4adcb99ca980113a314f1ad143a2e25c5a9"
        },
        "date": 1798569147852,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "reservoirs/hybridization_lorentzian",
            "value": 25.782128514056225,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "reservoirs/matsubara_kernel_64",
            "value": 88704,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=16480\nallocs=103\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "solvers/caldeira_leggett_covariance",
            "value": 31908,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=4288\nallocs=75\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "solvers/caldeira_leggett_susceptibility",
            "value": 43.89393939393939,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "solvers/exact_quadratic_current",
            "value": 114162,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=214048\nallocs=4564\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "solvers/exact_quadratic_retarded",
            "value": 241.90697674418604,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=640\nallocs=14\ncpu=AMD EPYC 9V74 80-Core Processor"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "id": "86cdb3a6c96f5179690b163cf0ff984d6687003c",
          "message": "Add Phase 2 symbolic Zubarev EOM and generic FeshbachResolvent core",
          "timestamp": "2026-12-29T18:12:35Z",
          "url": "https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/commit/86cdb3a6c96f5179690b163cf0ff984d6687003c"
        },
        "date": 1798570155491,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "reservoirs/hybridization_lorentzian",
            "value": 19.647943831494484,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=AMD EPYC 9V45 96-Core Processor"
          },
          {
            "name": "reservoirs/matsubara_kernel_64",
            "value": 64797,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=16480\nallocs=103\ncpu=AMD EPYC 9V45 96-Core Processor"
          },
          {
            "name": "solvers/caldeira_leggett_covariance",
            "value": 24687,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=4288\nallocs=75\ncpu=AMD EPYC 9V45 96-Core Processor"
          },
          {
            "name": "solvers/caldeira_leggett_susceptibility",
            "value": 34.54279959718026,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=AMD EPYC 9V45 96-Core Processor"
          },
          {
            "name": "solvers/exact_quadratic_current",
            "value": 81392,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=214048\nallocs=4564\ncpu=AMD EPYC 9V45 96-Core Processor"
          },
          {
            "name": "solvers/exact_quadratic_retarded",
            "value": 177.62435233160622,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=640\nallocs=14\ncpu=AMD EPYC 9V45 96-Core Processor"
          },
          {
            "name": "symbolic/feshbach_certified_poles",
            "value": 79870,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=253840\nallocs=3502\ncpu=AMD EPYC 9V45 96-Core Processor"
          },
          {
            "name": "symbolic/feshbach_value_and_derivative",
            "value": 435.505,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1664\nallocs=24\ncpu=AMD EPYC 9V45 96-Core Processor"
          },
          {
            "name": "symbolic/hubbard_i_eom_derive_close",
            "value": 14292,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=53168\nallocs=404\ncpu=AMD EPYC 9V45 96-Core Processor"
          },
          {
            "name": "symbolic/hubbard_i_retarded",
            "value": 92.41476091476092,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=240\nallocs=4\ncpu=AMD EPYC 9V45 96-Core Processor"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "30daee31614d321da565a3d92345517e9c5a5303",
          "message": "Fix CI dependencies, consolidate quality workflow, and refresh docs (#1)",
          "timestamp": "2026-12-30T10:45:38Z",
          "url": "https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/commit/30daee31614d321da565a3d92345517e9c5a5303"
        },
        "date": 1798631277183,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "reservoirs/hybridization_lorentzian",
            "value": 22.174698795180724,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "reservoirs/matsubara_kernel_64",
            "value": 80998,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=16480\nallocs=103\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "solvers/caldeira_leggett_covariance",
            "value": 27832,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=4288\nallocs=75\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "solvers/caldeira_leggett_susceptibility",
            "value": 39.85065590312816,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "solvers/exact_quadratic_current",
            "value": 94773,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=214048\nallocs=4564\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "solvers/exact_quadratic_retarded",
            "value": 184.26618705035972,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=640\nallocs=14\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "symbolic/feshbach_certified_poles",
            "value": 94276.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=253840\nallocs=3502\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "symbolic/feshbach_value_and_derivative",
            "value": 531.2184210526316,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1664\nallocs=24\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "symbolic/hubbard_i_eom_derive_close",
            "value": 12521,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=53168\nallocs=404\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "symbolic/hubbard_i_retarded",
            "value": 96.89465408805032,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=240\nallocs=4\ncpu=Intel(R) Xeon(R) 6975P-C"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "ac3755fa9d58c5aaf9e905041e2fbcd820c82874",
          "message": "Harden Phase 1 physics: Nambu metric, Caldeira-Leggett frames, tabulated damping, and KC.evaluate (#2)",
          "timestamp": "2026-12-30T10:45:39Z",
          "url": "https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/commit/ac3755fa9d58c5aaf9e905041e2fbcd820c82874"
        },
        "date": 1798632026559,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "reservoirs/hybridization_lorentzian",
            "value": 29.7035175879397,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "reservoirs/matsubara_kernel_64",
            "value": 115976,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=16480\nallocs=103\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "solvers/caldeira_leggett_covariance",
            "value": 37971,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=4336\nallocs=76\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "solvers/caldeira_leggett_susceptibility",
            "value": 52.71501014198783,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "solvers/exact_quadratic_current",
            "value": 143297,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=214048\nallocs=4564\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "solvers/exact_quadratic_retarded",
            "value": 293.8704318936877,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=640\nallocs=14\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "symbolic/feshbach_certified_poles",
            "value": 147184.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=253840\nallocs=3502\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "symbolic/feshbach_value_and_derivative",
            "value": 850.5641025641025,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1664\nallocs=24\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "symbolic/hubbard_i_eom_derive_close",
            "value": 19446,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=53168\nallocs=404\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "symbolic/hubbard_i_retarded",
            "value": 174.50877192982455,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=240\nallocs=4\ncpu=AMD EPYC 7763 64-Core Processor"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "01d4785d5559548e24b31aa5ee9e4035e109e104",
          "message": "Harden Phase 2 Zubarev EOM closures, lead elimination, and modularize (#3)",
          "timestamp": "2026-12-30T10:45:39Z",
          "url": "https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/commit/01d4785d5559548e24b31aa5ee9e4035e109e104"
        },
        "date": 1798633117132,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "reservoirs/hybridization_lorentzian",
            "value": 25.97289156626506,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "reservoirs/matsubara_kernel_64",
            "value": 88884,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=16480\nallocs=103\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "solvers/caldeira_leggett_covariance",
            "value": 31067,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=4336\nallocs=76\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "solvers/caldeira_leggett_susceptibility",
            "value": 43.93434343434343,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "solvers/exact_quadratic_current",
            "value": 111217,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=214048\nallocs=4564\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "solvers/exact_quadratic_retarded",
            "value": 274.068710359408,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=640\nallocs=14\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "symbolic/feshbach_certified_poles",
            "value": 112209,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=253840\nallocs=3502\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "symbolic/feshbach_value_and_derivative",
            "value": 628.1428571428571,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1664\nallocs=24\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "symbolic/hubbard_i_eom_derive_close",
            "value": 16715,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=54176\nallocs=413\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "symbolic/hubbard_i_retarded",
            "value": 143.13505747126436,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=240\nallocs=4\ncpu=AMD EPYC 9V74 80-Core Processor"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "b5579c20d539793099a25e2f8893f82e00792303",
          "message": "Harden FeshbachResolvent poles, residues, and non-Hermitian symbolic extraction (#4)",
          "timestamp": "2026-12-30T10:45:40Z",
          "url": "https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/commit/b5579c20d539793099a25e2f8893f82e00792303"
        },
        "date": 1798633711257,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "reservoirs/hybridization_lorentzian",
            "value": 22.54116465863454,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "reservoirs/matsubara_kernel_64",
            "value": 80380,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=16480\nallocs=103\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "solvers/caldeira_leggett_covariance",
            "value": 27997,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=4336\nallocs=76\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "solvers/caldeira_leggett_susceptibility",
            "value": 39.752774974772954,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "solvers/exact_quadratic_current",
            "value": 98712,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=214048\nallocs=4564\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "solvers/exact_quadratic_retarded",
            "value": 184.60142857142858,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=640\nallocs=14\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "symbolic/feshbach_certified_poles",
            "value": 71137.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=182816\nallocs=2443\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "symbolic/feshbach_value_and_derivative",
            "value": 540.8193717277487,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1664\nallocs=24\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "symbolic/hubbard_i_eom_derive_close",
            "value": 12859,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=54176\nallocs=413\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "symbolic/hubbard_i_retarded",
            "value": 107.28936170212766,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=240\nallocs=4\ncpu=Intel(R) Xeon(R) 6975P-C"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "c76df4c05191f3ed124c689bf6cff828c3e20fb9",
          "message": "Polish CI, enable Aqua ambiguities, remove unused dims policy, and hit 0 B hot-path allocations (#6)\n\n* Polish CI, enable Aqua ambiguities, drop unused dims policy, and hit 0 B hot-path allocations\n\n* Remove Changelog.md and changelog build/doc wiring",
          "timestamp": "2026-12-30T10:45:40Z",
          "url": "https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/commit/c76df4c05191f3ed124c689bf6cff828c3e20fb9"
        },
        "date": 1798634662128,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "reservoirs/hybridization_lorentzian",
            "value": 25.97289156626506,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "reservoirs/matsubara_kernel_64",
            "value": 88734,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=16480\nallocs=103\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "solvers/caldeira_leggett_covariance",
            "value": 31127,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=4336\nallocs=76\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "solvers/caldeira_leggett_susceptibility",
            "value": 43.935353535353535,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "solvers/exact_quadratic_current",
            "value": 26900,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=5248\nallocs=64\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "solvers/exact_quadratic_retarded",
            "value": 205.19648562300318,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=640\nallocs=14\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "symbolic/feshbach_certified_poles",
            "value": 82534,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=182816\nallocs=2443\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "symbolic/feshbach_value_and_derivative",
            "value": 605.6077348066299,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1664\nallocs=24\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "symbolic/hubbard_i_eom_derive_close",
            "value": 16515,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=54176\nallocs=413\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "symbolic/hubbard_i_retarded",
            "value": 141.7024221453287,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=240\nallocs=4\ncpu=AMD EPYC 9V74 80-Core Processor"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "name": "Orjan Ameye",
            "username": "oameye",
            "email": "orjan.ameye@hotmail.com"
          },
          "committer": {
            "name": "GitHub",
            "username": "web-flow",
            "email": "noreply@github.com"
          },
          "id": "9001d402fb9bc35aec37e8597898d00ecc9378b5",
          "message": "docs: build comprehensive manual, theory pages, examples, and README (#7)\n\n* docs: build comprehensive manual, theory pages, examples, and README\n\nUpgrade documentation to match the GraphCombinations.jl / SecondQuantizedAlgebra.jl\nstructure:\n- Add Schwinger-Keldysh contour SVG logo and DocumenterLandingPage hero with\n  feature cards and executed quick-start blocks\n- Expand all seven Manual chapters with narrative prose, choice tables,\n  executed @example blocks, CairoMakie physics figures, and canonical @docs\n- Add compact Theory pages covering Schwinger-Keldysh conventions, Zubarev\n  EOM hierarchies, and Feshbach-Schur resolvent projection\n- Add Developer manual (contributing and extending guides)\n- Upgrade Literate examples with figures and add a squeezed Nambu-Keldysh\n  parametric instability example; switch Literate runner to DefaultFlavor\n  for external PNG assets\n- Pin Latexify compat to 0.16 in docs/ and examples/ so CairoMakie resolves\n  Unitful >= 1.25 on Julia 1.13\n- Upgrade README.md with centered logo, badges, installation, and quick-start\n  snippets\n\n* docs: update logo to Dyson self-energy bubble (C1) and add favicon.ico\n\n* compat: allow GraphCombinations 0.9 in Project.toml\n\n* compat: bump GraphCombinations compat to 0.9",
          "timestamp": "2026-12-30T16:53:49Z",
          "url": "https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/commit/9001d402fb9bc35aec37e8597898d00ecc9378b5"
        },
        "date": 1798650420150,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "reservoirs/hybridization_lorentzian",
            "value": 22.92871485943775,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "reservoirs/matsubara_kernel_64",
            "value": 81233,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=16480\nallocs=103\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "solvers/caldeira_leggett_covariance",
            "value": 28139,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=4336\nallocs=76\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "solvers/caldeira_leggett_susceptibility",
            "value": 40.08879919273461,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=0\nallocs=0\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "solvers/exact_quadratic_current",
            "value": 23368,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=5248\nallocs=64\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "solvers/exact_quadratic_retarded",
            "value": 153.69852034525277,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=640\nallocs=14\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "symbolic/feshbach_certified_poles",
            "value": 71620.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=182816\nallocs=2443\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "symbolic/feshbach_value_and_derivative",
            "value": 541.9554973821989,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1664\nallocs=24\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "symbolic/hubbard_i_eom_derive_close",
            "value": 12607,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=54176\nallocs=413\ncpu=Intel(R) Xeon(R) 6975P-C"
          },
          {
            "name": "symbolic/hubbard_i_retarded",
            "value": 107.74681528662421,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=240\nallocs=4\ncpu=Intel(R) Xeon(R) 6975P-C"
          }
        ]
      }
    ]
  }
}