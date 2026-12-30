window.BENCHMARK_DATA = {
  "lastUpdate": 1798649298962,
  "repoUrl": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl",
  "entries": {
    "Benchmark Results": [
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "5a41b992aa4c2e12f0e4531d0fcdb0e9acafd2f1",
          "message": "build: run JET in its own CI job (#515)",
          "timestamp": "2026-07-27T12:18:31+02:00",
          "tree_id": "382ef829bfaa3f8d7e160a19d59873dd0298c91a",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/5a41b992aa4c2e12f0e4531d0fcdb0e9acafd2f1"
        },
        "date": 1785148725751,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1436543,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1124800\nallocs=18337\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 328592839,
            "unit": "ns",
            "extra": "gctime=0\nmemory=40391296\nallocs=788359\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 26791197482,
            "unit": "ns",
            "extra": "gctime=1690959519\nmemory=12383798448\nallocs=300302179\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 31140206122,
            "unit": "ns",
            "extra": "gctime=1905224258\nmemory=14484586160\nallocs=346598942\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 11309513,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2468888\nallocs=63882\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 605825,
            "unit": "ns",
            "extra": "gctime=0\nmemory=530880\nallocs=6849\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 301079.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=284864\nallocs=1687\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 116136.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207568\nallocs=3010\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 117046,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207568\nallocs=3010\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 431489096,
            "unit": "ns",
            "extra": "gctime=0\nmemory=72679344\nallocs=1644498\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 271552947,
            "unit": "ns",
            "extra": "gctime=0\nmemory=47428976\nallocs=1086198\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 138115669,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34294712\nallocs=798612\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "02e0cb4eb21119420456e097afd046bf24d841a5",
          "message": "fix: accept any parameter map in ODEProblem and friends (#516)",
          "timestamp": "2026-07-27T13:48:11+02:00",
          "tree_id": "ec91c32e2e1f510c086524c09e35a269306df5b7",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/02e0cb4eb21119420456e097afd046bf24d841a5"
        },
        "date": 1785154604682,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1627595,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1124800\nallocs=18337\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 363345046,
            "unit": "ns",
            "extra": "gctime=0\nmemory=40371176\nallocs=788186\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 29484220982,
            "unit": "ns",
            "extra": "gctime=1410000975\nmemory=12383239056\nallocs=300255563\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 36848138900,
            "unit": "ns",
            "extra": "gctime=1701580834\nmemory=14484490344\nallocs=346600564\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 15308156.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2468888\nallocs=63882\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 941565,
            "unit": "ns",
            "extra": "gctime=0\nmemory=530880\nallocs=6849\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 356535,
            "unit": "ns",
            "extra": "gctime=0\nmemory=284864\nallocs=1687\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 142005,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207888\nallocs=3018\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 142355,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207888\nallocs=3018\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 446841890,
            "unit": "ns",
            "extra": "gctime=0\nmemory=72679328\nallocs=1644498\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 290341872,
            "unit": "ns",
            "extra": "gctime=0\nmemory=47428976\nallocs=1086198\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 149840476,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34295048\nallocs=798612\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "a716ade1e5c764819d6f7f090d65fe2be4d2037c",
          "message": "fix: evaluate the Jacobian implicitly when deriving it symbolically is hopeless (#518)",
          "timestamp": "2026-07-27T18:27:50+02:00",
          "tree_id": "047e32781079392657c5ee77ee6fdbcca70d79b6",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/a716ade1e5c764819d6f7f090d65fe2be4d2037c"
        },
        "date": 1785171342439,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1726543,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1124800\nallocs=18337\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 363015330,
            "unit": "ns",
            "extra": "gctime=0\nmemory=40599064\nallocs=794855\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 26745742969,
            "unit": "ns",
            "extra": "gctime=1511696907\nmemory=12383604344\nallocs=300305993\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 31837621444,
            "unit": "ns",
            "extra": "gctime=1756066953\nmemory=14486380216\nallocs=346689868\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 14251947,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2466800\nallocs=63880\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 1241458,
            "unit": "ns",
            "extra": "gctime=0\nmemory=530880\nallocs=6849\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 365941,
            "unit": "ns",
            "extra": "gctime=0\nmemory=284864\nallocs=1687\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 144400.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207888\nallocs=3018\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 144932,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207888\nallocs=3018\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 470069155,
            "unit": "ns",
            "extra": "gctime=0\nmemory=72679328\nallocs=1644498\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 299888831.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=47428976\nallocs=1086198\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 151629868,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34295448\nallocs=798612\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "7362269c05fdc595ecfb1cc013fa21714712153b",
          "message": "perf: project all harmonics of an equation in one pass (#519)",
          "timestamp": "2026-07-27T19:25:33+02:00",
          "tree_id": "e4388e9bf70f5f1cc9df8a99b5475f1d5cc929d2",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/7362269c05fdc595ecfb1cc013fa21714712153b"
        },
        "date": 1785173897923,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1865016,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1124800\nallocs=18337\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 230318107,
            "unit": "ns",
            "extra": "gctime=0\nmemory=21589968\nallocs=414040\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 26196757903,
            "unit": "ns",
            "extra": "gctime=1508911443\nmemory=12382808816\nallocs=300226134\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 30537298628,
            "unit": "ns",
            "extra": "gctime=1844493863\nmemory=14408957704\nallocs=346519779\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 12486739,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2470264\nallocs=63861\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 964228,
            "unit": "ns",
            "extra": "gctime=0\nmemory=530880\nallocs=6849\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 354492,
            "unit": "ns",
            "extra": "gctime=0\nmemory=284864\nallocs=1687\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 153200,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207888\nallocs=3018\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 154146.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207888\nallocs=3018\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 479413474,
            "unit": "ns",
            "extra": "gctime=0\nmemory=72679328\nallocs=1644498\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 308542039,
            "unit": "ns",
            "extra": "gctime=0\nmemory=47428976\nallocs=1086198\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 156340395,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34294856\nallocs=798612\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "972309678bff278efb0319857b59d91a13f0f547",
          "message": "fix: give each natural variable its own harmonic in the van der Pol ansatz (#521)",
          "timestamp": "2026-07-28T15:17:37+02:00",
          "tree_id": "499ea9729ec387095106032266c30a240cb100a5",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/972309678bff278efb0319857b59d91a13f0f547"
        },
        "date": 1785245879408,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1790164,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1124800\nallocs=18337\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 174267234,
            "unit": "ns",
            "extra": "gctime=0\nmemory=17023784\nallocs=314015\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 180698139,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18955064\nallocs=377101\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1008579750.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=342914832\nallocs=6887031\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 9787165,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2399440\nallocs=62203\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 746633,
            "unit": "ns",
            "extra": "gctime=0\nmemory=530880\nallocs=6849\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 343457.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=284864\nallocs=1687\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 155369,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207888\nallocs=3018\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 155685,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207888\nallocs=3018\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 476411240,
            "unit": "ns",
            "extra": "gctime=0\nmemory=72576240\nallocs=1642014\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 301618386.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=47325872\nallocs=1083714\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 148035680,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34190232\nallocs=796078\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "c339669a930dcf20dab39da1ed9ad2429366e67a",
          "message": "fix: reject equations that are not polynomial in the variables (#520)",
          "timestamp": "2026-07-28T18:11:52+02:00",
          "tree_id": "ee308f644ab8f91a9e9417b6d0dd6e3a9810da48",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/c339669a930dcf20dab39da1ed9ad2429366e67a"
        },
        "date": 1785256092452,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1879824,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1124800\nallocs=18337\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 166620084,
            "unit": "ns",
            "extra": "gctime=0\nmemory=16919240\nallocs=310891\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 178043876,
            "unit": "ns",
            "extra": "gctime=0\nmemory=19035008\nallocs=377873\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 960055071,
            "unit": "ns",
            "extra": "gctime=0\nmemory=341972384\nallocs=6861889\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 9572524.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2402936\nallocs=62373\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 743743,
            "unit": "ns",
            "extra": "gctime=0\nmemory=530880\nallocs=6849\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 350690,
            "unit": "ns",
            "extra": "gctime=0\nmemory=284864\nallocs=1687\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 157978,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207888\nallocs=3018\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 158229,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207888\nallocs=3018\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 481553210,
            "unit": "ns",
            "extra": "gctime=0\nmemory=72576256\nallocs=1642014\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 297302952,
            "unit": "ns",
            "extra": "gctime=0\nmemory=47325872\nallocs=1083714\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 152957891,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34190008\nallocs=796078\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "45353c5dc6a86df5e7c316e7313395ae8c94c3f9",
          "message": "Make symbolic Jacobians explicit opt-in (#524)\n\n* Make the rearranged Jacobian opt-in\n\n`get_harmonic_equations` derived the Jacobian of the rearranged system on every\ncall. The rearrangement is a symbolic mass-matrix inversion whose cost grows\ncombinatorially with the number of harmonics, and it dominates the runtime of\nthis function on larger systems.\n\nNothing in the stability analysis reads the field: `HarmonicSteadyState`\nevaluates the Jacobian implicitly, solving for the derivatives numerically once\nthe parameters have values. That agrees with the rearranged matrix at every\nsteady state, which is the only place it is evaluated.\n\nRename the kwarg `jacobian` to `explicit_jacobian` and default it to `false`, so\nderiving the matrix is something you ask for when you want to inspect it.\n\n* Validate opt-in Jacobians and repair current CI\n\n* Require Julia 1.13 and resolve coordinated Git sources\n\n* Test Git source revisions without forcing registered releases\n\n* Remove obsolete Julia LTS documentation comment\n\n* Use benchmark source declarations without modifying the project",
          "timestamp": "2026-10-13T10:24:24+02:00",
          "tree_id": "9a18518631828b5c1d335cb9b300015d03e8cfde",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/45353c5dc6a86df5e7c316e7313395ae8c94c3f9"
        },
        "date": 1791881248238,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1369570,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1317520\nallocs=22498\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 193174240,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14141328\nallocs=259502\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 238789173.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18913424\nallocs=363670\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1087840846,
            "unit": "ns",
            "extra": "gctime=0\nmemory=338783080\nallocs=6619879\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 7798715.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=995592\nallocs=24339\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 796303,
            "unit": "ns",
            "extra": "gctime=0\nmemory=571488\nallocs=7768\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 308168.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=305520\nallocs=2133\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 141874,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 141112.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 425092539.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=71599040\nallocs=1609835\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 265499737,
            "unit": "ns",
            "extra": "gctime=0\nmemory=46838272\nallocs=1068935\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 115155701,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33894680\nallocs=786846\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "41898282+github-actions[bot]@users.noreply.github.com",
            "name": "github-actions[bot]",
            "username": "github-actions[bot]"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "dfb69ad9f426c02c30298192599cafcedf360e35",
          "message": "CompatHelper: bump compat for DocStringExtensions to 0.10, (keep existing compat) (#534)\n\nCo-authored-by: CompatHelper Julia <compathelper_noreply@julialang.org>",
          "timestamp": "2026-10-15T09:38:07+02:00",
          "tree_id": "0cc88fc7fbedd1a8860d3849539481127f902ef0",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/dfb69ad9f426c02c30298192599cafcedf360e35"
        },
        "date": 1792051065599,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1318313,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1317520\nallocs=22498\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 213795112,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14141392\nallocs=259504\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 253616697,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18913424\nallocs=363670\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1078108123,
            "unit": "ns",
            "extra": "gctime=0\nmemory=339081224\nallocs=6619891\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 8171624,
            "unit": "ns",
            "extra": "gctime=0\nmemory=995912\nallocs=24349\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 830250,
            "unit": "ns",
            "extra": "gctime=0\nmemory=571488\nallocs=7768\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 307604.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=305520\nallocs=2133\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 143188,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 142276,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 435982705,
            "unit": "ns",
            "extra": "gctime=0\nmemory=71599344\nallocs=1609844\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 270580007,
            "unit": "ns",
            "extra": "gctime=0\nmemory=46838560\nallocs=1068944\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 118466294,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33898312\nallocs=786855\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "8b0c2a7479dfea3635ce47e69b8eaeee468298a7",
          "message": "Lower derivative states canonically for ModelingToolkit conversion (#531)",
          "timestamp": "2026-10-17T15:19:37+02:00",
          "tree_id": "84def0c04df478df94900c36f4fe80bb6732287a",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/8b0c2a7479dfea3635ce47e69b8eaeee468298a7"
        },
        "date": 1792244288946,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1012905,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1317168\nallocs=22498\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 148656246,
            "unit": "ns",
            "extra": "gctime=0\nmemory=13682928\nallocs=256839\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 193332991,
            "unit": "ns",
            "extra": "gctime=0\nmemory=18522184\nallocs=360839\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 718447635.5,
            "unit": "ns",
            "extra": "gctime=32675129.5\nmemory=330180576\nallocs=6566662\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 5428299,
            "unit": "ns",
            "extra": "gctime=0\nmemory=985192\nallocs=23991\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 578844,
            "unit": "ns",
            "extra": "gctime=0\nmemory=571840\nallocs=7776\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 234174,
            "unit": "ns",
            "extra": "gctime=0\nmemory=305872\nallocs=2141\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 122144,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207536\nallocs=3009\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 120432,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207536\nallocs=3009\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 329938288.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=71599328\nallocs=1609844\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 209158469,
            "unit": "ns",
            "extra": "gctime=0\nmemory=46838560\nallocs=1068944\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 104297769.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33895304\nallocs=786856\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "c5bda9211e71ec40f67878730ea4d538adc7ef3a",
          "message": "Adapt to the HarmonicKind enum of QuestBase 0.6 (#539)\n\n* Adapt to the HarmonicKind enum of QuestBase 0.6\n\n* Point the sources at the paired refactor/harmonic-kind branches\n\nRevert to main/master once the QuestBase, HarmonicBalance and HarmonicSteadyState\nPRs are merged.\n\n* Source QuestBase from main again, now that QuestBase.jl#97 is merged\n\n* Point the benchmark environment at QuestBase 0.6 and the paired HSS branch",
          "timestamp": "2026-10-19T10:20:20+02:00",
          "tree_id": "53d37d7ecbc112bbfd29bc72647778317e8383ca",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/c5bda9211e71ec40f67878730ea4d538adc7ef3a"
        },
        "date": 1792399083822,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 745022,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1317168\nallocs=22498\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 418659,
            "unit": "ns",
            "extra": "gctime=0\nmemory=286048\nallocs=5385\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 54644414,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2635256\nallocs=53976\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 148587927,
            "unit": "ns",
            "extra": "gctime=0\nmemory=28422960\nallocs=549445\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 3736729,
            "unit": "ns",
            "extra": "gctime=0\nmemory=929976\nallocs=23197\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 385072,
            "unit": "ns",
            "extra": "gctime=0\nmemory=571840\nallocs=7776\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 175485,
            "unit": "ns",
            "extra": "gctime=0\nmemory=305872\nallocs=2141\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 92040,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207536\nallocs=3009\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 90847,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207536\nallocs=3009\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 242879550,
            "unit": "ns",
            "extra": "gctime=0\nmemory=71549784\nallocs=1609202\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 148195124,
            "unit": "ns",
            "extra": "gctime=0\nmemory=46789016\nallocs=1068302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 74684448,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33845360\nallocs=786214\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "6ab22159a4f956694ce302dab951216a2cb31adf",
          "message": "Average to arbitrary order by Hori-Deprit Lie transforms (#540)\n\n* Average to arbitrary order by Hori-Deprit Lie transforms\n\nget_krylov_equations now accepts any order. The slow flow is computed by\nDeprit's triangle on the Fourier coefficients of the van der Pol field,\nheld as sparse Laurent polynomials with packed exponents, so the\nrecursion only multiplies, adds and differentiates polynomials. Orders 1\nand 2 coincide with the classical Krylov-Bogoliubov expansion.\n\nThe v quadratures are now reflected consistently. The previous\nconvention change was a no-op, so v carried the wrong sign relative to\nthe printed ansatz; the first-order flow now equals that of\nget_harmonic_equations.\n\n* Test the averaged flow against the full ODE\n\nTwo oscillators at ω and 3ω: halving the coupling strength must divide\nthe Floquet error of order N by 2^(N+1) and the fixed-point error by\n2^N, with and without damping. The undamped orbit is even in time, and\nthe damped one fixes the sign of v1. Benchmark order 3 of the parametron.\n\n* Format\n\n* Assign the differentiated variable once, so no closure boxes it\n\nCloses #482.",
          "timestamp": "2026-10-19T10:52:38+02:00",
          "tree_id": "6e8b770edd5fd2e2572b94b980f1d70d1ed76467",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/6ab22159a4f956694ce302dab951216a2cb31adf"
        },
        "date": 1792401408723,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1277249,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1317168\nallocs=22498\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 888395,
            "unit": "ns",
            "extra": "gctime=0\nmemory=285376\nallocs=5343\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 75136492,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1691312\nallocs=35306\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 86002907.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2330736\nallocs=45385\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 126811570,
            "unit": "ns",
            "extra": "gctime=0\nmemory=5639016\nallocs=78939\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 7440511,
            "unit": "ns",
            "extra": "gctime=0\nmemory=926936\nallocs=23017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 792071,
            "unit": "ns",
            "extra": "gctime=0\nmemory=571840\nallocs=7776\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 295519,
            "unit": "ns",
            "extra": "gctime=0\nmemory=305872\nallocs=2141\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 141584,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 140812,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 417844097.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=71549480\nallocs=1609193\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 268963679,
            "unit": "ns",
            "extra": "gctime=0\nmemory=46788728\nallocs=1068293\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 132260918.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33847712\nallocs=786205\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "2f75607630677f509f42d5f92ab81a65fdc56a20",
          "message": "Source HarmonicSteadyState from main and drop the time-domain stability section (#541)\n\nHarmonicSteadyState.jl#171 is merged, so the paired branch is no longer\nneeded. The manual section documented the time-domain is_stable, which\nHarmonicSteadyState.jl#164 removes; the Jacobian classification gives\nlinear stability exactly.",
          "timestamp": "2026-10-19T11:39:05+02:00",
          "tree_id": "7081bbe36f031ad2bffd885f64f0b5bbbb0e8500",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/2f75607630677f509f42d5f92ab81a65fdc56a20"
        },
        "date": 1792403250866,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1281370.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1317168\nallocs=22498\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 805276.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=284288\nallocs=5342\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 70556940,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1691344\nallocs=35306\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 85024103,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2330704\nallocs=45385\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 124650581,
            "unit": "ns",
            "extra": "gctime=0\nmemory=5639224\nallocs=78939\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 6740906.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=926936\nallocs=23017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 537026.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=531584\nallocs=6478\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 238541,
            "unit": "ns",
            "extra": "gctime=0\nmemory=295888\nallocs=1789\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 151519,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 150031.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 419221177,
            "unit": "ns",
            "extra": "gctime=0\nmemory=71549496\nallocs=1609193\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 268709870,
            "unit": "ns",
            "extra": "gctime=0\nmemory=46788728\nallocs=1068293\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 160637896,
            "unit": "ns",
            "extra": "gctime=0\nmemory=33843984\nallocs=786110\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "2dfcf590dc32e5970e29f9193902e46e833a3118",
          "message": "Document the second-order linearisation (degree=3) (#542)\n\n* Document the second-order linearisation and degree=3\n\nExplain how keeping the second slow-time derivatives turns the stability\nanalysis into the quadratic eigenvalue problem of Hill's method, and why one\neigenvalue per Floquet exponent is kept. The manual, the classification and\nlinear-response tutorials and the degree docstring point to it, and the\nlinear-response tutorial shows that degree=3 removes the bending of the\nLorentzian spectrum.\n\n* Tell the edge pair apart by its eigenvector in the stability background\n\n* format\n\n* Tighten second-order stability docs and docstring",
          "timestamp": "2026-12-08T21:57:21+01:00",
          "tree_id": "cffc8a6d372020ab2bbc7162288cd6338257337f",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/2dfcf590dc32e5970e29f9193902e46e833a3118"
        },
        "date": 1796764878019,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 6545143,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1267328\nallocs=24754\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 779946,
            "unit": "ns",
            "extra": "gctime=0\nmemory=284032\nallocs=5338\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 59362293.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1695472\nallocs=35466\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 70538569.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2333008\nallocs=45525\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 108170915,
            "unit": "ns",
            "extra": "gctime=0\nmemory=4866632\nallocs=79103\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 7061212,
            "unit": "ns",
            "extra": "gctime=0\nmemory=873752\nallocs=22191\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Jacobian Response",
            "value": 649500,
            "unit": "ns",
            "extra": "gctime=0\nmemory=541296\nallocs=6886\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Rotating frame/Jacobian Response",
            "value": 2460506,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2237344\nallocs=122765\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 155229.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 154302,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 443208523,
            "unit": "ns",
            "extra": "gctime=0\nmemory=74869832\nallocs=1640293\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 289624038,
            "unit": "ns",
            "extra": "gctime=0\nmemory=48068776\nallocs=1079193\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 149083560,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34430296\nallocs=790321\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "39f0c6fa362ff7680149f4011550ed830f58f985",
          "message": "Leave ODEProblem of a HarmonicEquation to HarmonicSteadyState (#547)\n\nModelingToolkitBaseExt and the TimeEvolution extension of HarmonicSteadyState\nboth added an ODEProblem method for a HarmonicEquation, with different\nsignatures, so its meaning depended on the loaded extension. The MTK extension\nkeeps System(eom) and System(diff_eq), and ODEProblem of a DifferentialEquation,\nbut drops its ODEProblem, SteadyStateProblem and NonlinearProblem methods of a\nHarmonicEquation: the MTK route is now ODEProblem(System(eom), values, tspan).\n\nRefs QuantumEngineeredSystems/HarmonicSteadyState.jl#175",
          "timestamp": "2026-12-11T17:08:31+01:00",
          "tree_id": "5558a960fe07da8e413603282df9e5439ad6a8b7",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/39f0c6fa362ff7680149f4011550ed830f58f985"
        },
        "date": 1797007998812,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1479329.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1249304\nallocs=23696\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 1387204,
            "unit": "ns",
            "extra": "gctime=0\nmemory=520312\nallocs=10683\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 49877715,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2122896\nallocs=44081\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 68963876,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3730528\nallocs=73757\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 160910541,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12692544\nallocs=214722\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 5308700,
            "unit": "ns",
            "extra": "gctime=0\nmemory=873752\nallocs=22191\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 5814785.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2381888\nallocs=47018\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 6254245.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2947664\nallocs=58413\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 125505,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 124984,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 326946831,
            "unit": "ns",
            "extra": "gctime=0\nmemory=74869448\nallocs=1640293\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 207116931.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=48070952\nallocs=1079193\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 124072437,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34423576\nallocs=790301\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "777f9cc6a9f38e7ad3f8c34fe6e11313453b85bc",
          "message": "Format HarmonicEquation.jl (#559)\n\nFormat HarmonicEquation.jl as the format check asks",
          "timestamp": "2026-12-11T21:18:11+01:00",
          "tree_id": "7266ed611f04ee99a9464cff9b3168d63cc2cc66",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/777f9cc6a9f38e7ad3f8c34fe6e11313453b85bc"
        },
        "date": 1797021599774,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1024778.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1249304\nallocs=23696\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 992986,
            "unit": "ns",
            "extra": "gctime=0\nmemory=520376\nallocs=10685\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 36957403,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2122992\nallocs=44084\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 74466869.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3733344\nallocs=73745\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 142229590.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12688224\nallocs=214669\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 4037332,
            "unit": "ns",
            "extra": "gctime=0\nmemory=874072\nallocs=22201\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 4399631.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2382208\nallocs=47028\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 4701249,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2947984\nallocs=58423\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 108644,
            "unit": "ns",
            "extra": "gctime=0\nmemory=208176\nallocs=3025\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 107993,
            "unit": "ns",
            "extra": "gctime=0\nmemory=208176\nallocs=3025\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 267951231,
            "unit": "ns",
            "extra": "gctime=0\nmemory=74868984\nallocs=1640302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 165793043,
            "unit": "ns",
            "extra": "gctime=0\nmemory=48071528\nallocs=1079202\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 99932155,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34429400\nallocs=790330\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "6887d4b9b32f8842cb09f0a22a7f95b90229c757",
          "message": "Document degree for rotated variables of higher order (#556)\n\nDocument the degree that keeps all derivatives of an order-n variable",
          "timestamp": "2026-12-11T21:57:09+01:00",
          "tree_id": "f104809846c89ca50d2e0c786d93495564c1ff10",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/6887d4b9b32f8842cb09f0a22a7f95b90229c757"
        },
        "date": 1797023092959,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 932622,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1249304\nallocs=23696\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 934685,
            "unit": "ns",
            "extra": "gctime=0\nmemory=520376\nallocs=10685\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 40197711,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2122576\nallocs=44094\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 62569108,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3730072\nallocs=73751\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 141404284,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12698368\nallocs=214782\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 3764769,
            "unit": "ns",
            "extra": "gctime=0\nmemory=874072\nallocs=22201\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 3772506,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2382208\nallocs=47028\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 4176536,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2947984\nallocs=58423\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 98667,
            "unit": "ns",
            "extra": "gctime=0\nmemory=208176\nallocs=3025\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 100369,
            "unit": "ns",
            "extra": "gctime=0\nmemory=208176\nallocs=3025\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 238570072,
            "unit": "ns",
            "extra": "gctime=0\nmemory=74868232\nallocs=1640302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 146708912.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=48071480\nallocs=1079202\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 88663880,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34429464\nallocs=790330\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "c70c99216ccda924f37c5ce2ec547e6db7024136",
          "message": "Stop loading HarmonicSteadyState from HarmonicBalance (#553)\n\n* Stop loading HarmonicSteadyState from HarmonicBalance\n\n* Format",
          "timestamp": "2026-12-11T21:57:25+01:00",
          "tree_id": "b8a918eab20de51919706f9e092a45994f6b50f4",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/c70c99216ccda924f37c5ce2ec547e6db7024136"
        },
        "date": 1797023860569,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1328274,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1249400\nallocs=23698\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 1354526,
            "unit": "ns",
            "extra": "gctime=0\nmemory=518552\nallocs=10603\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 46964796,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2119488\nallocs=43994\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 70552105,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3712400\nallocs=73163\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 149817049,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12608296\nallocs=211635\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 5073171,
            "unit": "ns",
            "extra": "gctime=0\nmemory=871064\nallocs=22023\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 5774451,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2379616\nallocs=46880\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 6180646,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2945168\nallocs=58267\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 123641,
            "unit": "ns",
            "extra": "gctime=0\nmemory=208176\nallocs=3025\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 123846.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=208176\nallocs=3025\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 326723406,
            "unit": "ns",
            "extra": "gctime=0\nmemory=74870904\nallocs=1640293\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 207885012.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=48070024\nallocs=1079193\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 124379749.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34430392\nallocs=790371\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "0aeb4949c34d7257b1751bcbb511185a36b69c8b",
          "message": "Differentiate each term only by the probes it contains (#555)\n\n* Differentiate each term only by the probes it contains\n\n* Format",
          "timestamp": "2026-12-12T10:57:34+01:00",
          "tree_id": "d4fc2b041422cda00faea7ab4656880d11b2be7a",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/0aeb4949c34d7257b1751bcbb511185a36b69c8b"
        },
        "date": 1797070164814,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 981682,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1249304\nallocs=23696\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 692766,
            "unit": "ns",
            "extra": "gctime=0\nmemory=449944\nallocs=8339\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 43908628,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2099840\nallocs=43272\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 69095938,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3693752\nallocs=72131\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 151935806.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12591896\nallocs=210274\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 3756322,
            "unit": "ns",
            "extra": "gctime=0\nmemory=871384\nallocs=22033\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 3957676,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2379936\nallocs=46890\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 4390882,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2945488\nallocs=58277\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 98168,
            "unit": "ns",
            "extra": "gctime=0\nmemory=208176\nallocs=3025\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 98539,
            "unit": "ns",
            "extra": "gctime=0\nmemory=208176\nallocs=3025\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 260879556.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=74869576\nallocs=1640302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 157049595.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=48070584\nallocs=1079202\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 95120180,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34432856\nallocs=790380\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "0412c5ab579e65ebd172df6e820b3679bc72ccae",
          "message": "Jacobian of harmonic equations with higher slow-time derivatives (#557)\n\nget_Jacobian lowers harmonic equations of higher order to a first-order flow",
          "timestamp": "2026-12-12T10:59:09+01:00",
          "tree_id": "f3e4d91ff937ca2e50fa25202e42bde3464f5495",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/0412c5ab579e65ebd172df6e820b3679bc72ccae"
        },
        "date": 1797070298494,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1348622,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1249304\nallocs=23696\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 1045204,
            "unit": "ns",
            "extra": "gctime=0\nmemory=449880\nallocs=8337\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 44260274,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2098112\nallocs=43241\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 74697538.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3692008\nallocs=72145\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 147106026,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12612152\nallocs=210376\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 5076266,
            "unit": "ns",
            "extra": "gctime=0\nmemory=871064\nallocs=22023\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 5791062,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2379616\nallocs=46880\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 6149390,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2945168\nallocs=58267\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 129535,
            "unit": "ns",
            "extra": "gctime=0\nmemory=208176\nallocs=3025\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 127732,
            "unit": "ns",
            "extra": "gctime=0\nmemory=208176\nallocs=3025\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 329832244.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=74870440\nallocs=1640293\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 207850251.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=48070632\nallocs=1079193\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 126199780,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34429512\nallocs=790371\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "496fce664ca98e3a5ac97471042117e58c8d9727",
          "message": "Keep the derivatives of unrotated variables in slow_flow (#554)\n\n* Keep the derivatives of unrotated variables in slow_flow\n\n* Format\n\n* Decide rotation from the harmonic variables, which include lowered derivatives",
          "timestamp": "2026-12-12T10:56:56+01:00",
          "tree_id": "96643f99c7d35c0a7bc057155ce5d83393f2ca47",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/496fce664ca98e3a5ac97471042117e58c8d9727"
        },
        "date": 1797070934975,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1790204.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1249304\nallocs=23696\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 1912727,
            "unit": "ns",
            "extra": "gctime=0\nmemory=518616\nallocs=10605\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 51618325,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2119840\nallocs=43978\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 73941163.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3711704\nallocs=73114\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 162934895,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12589496\nallocs=211564\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 7043952.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=871384\nallocs=22033\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 7300368,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2379936\nallocs=46890\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 7708148,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2945488\nallocs=58277\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 143309,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 143714.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=207856\nallocs=3017\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 407085792,
            "unit": "ns",
            "extra": "gctime=0\nmemory=74872008\nallocs=1640302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 260677653,
            "unit": "ns",
            "extra": "gctime=0\nmemory=48070488\nallocs=1079202\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 154023145,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34431944\nallocs=790380\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "d4e90b735b2e5083d5e1b85aed2c0d758b8954e6",
          "message": "Krylov-Bogoliubov for variables of any order and several harmonics (#558)\n\n* Krylov-Bogoliubov frames for variables of any order: one amplitude per state\n\n* Pass no read-outs from lie_transform_average; drop the unused diff2term import",
          "timestamp": "2026-12-12T11:21:19+01:00",
          "tree_id": "7180bbc3e9d61abec5cca02aec84aba4cde8d903",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/d4e90b735b2e5083d5e1b85aed2c0d758b8954e6"
        },
        "date": 1797072283103,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 1483424,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1249304\nallocs=23696\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 1280580,
            "unit": "ns",
            "extra": "gctime=0\nmemory=449944\nallocs=8339\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 47198454,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2116832\nallocs=43762\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 71335343,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3711560\nallocs=72659\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 160491804,
            "unit": "ns",
            "extra": "gctime=0\nmemory=12619496\nallocs=210814\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 6095007.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=871384\nallocs=22033\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 9407703.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2384112\nallocs=46894\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 9890672,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2945488\nallocs=58277\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 129085.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=208176\nallocs=3025\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 128975,
            "unit": "ns",
            "extra": "gctime=0\nmemory=208176\nallocs=3025\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 414692517,
            "unit": "ns",
            "extra": "gctime=0\nmemory=74871528\nallocs=1640302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 265671530,
            "unit": "ns",
            "extra": "gctime=0\nmemory=48070136\nallocs=1079202\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 153550927,
            "unit": "ns",
            "extra": "gctime=0\nmemory=34430744\nallocs=790380\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "358fcf5370fee092f01f7cb5fd4495cbc16c9979",
          "message": "Split Lie transform module and clean up package boundaries (#563)\n\n* Split Lie transform module and clean up package boundaries\n\n* Address review feedback: drop private flatten import, export fourier_transform as public\n\n* Update docs and examples for HarmonicSteadyState 0.7.0 static API\n\n- Bump HarmonicSteadyState compat in docs/Project.toml to 0.7.\n- Register PlotsTimeEvolutionExt in docs/make.jl modules so ODESolution plot docs resolve.\n- Document new HarmonicSteadyState 0.7.0 exported strategies in docs/src/manual/API.md and docs/src/manual/methods.md (removing HC-owned TotalDegree/Polyhedral @docs blocks).\n- Migrate examples/*.jl and docs/src/examples/*.md from bare TotalDegree() and show_progress kwargs to Pointwise(TotalDegree()) / WarmUp(; show_progress=false), and fix state_dependent_perturbation for compile_jacobian=false and HC v3 solve syntax.\n\n* Fix state_dependent_perturbation example for HC v3 and SLP Jacobian\n\n* Update benchmarks for HarmonicSteadyState 0.7.0 static API\n\n* Remove undeclared HomotopyContinuation source from benchmarks/Project.toml",
          "timestamp": "2026-12-27T08:57:52+01:00",
          "tree_id": "76883b2ebafb16ca1bf10c51f4b72647cc86984e",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/358fcf5370fee092f01f7cb5fd4495cbc16c9979"
        },
        "date": 1798359304652,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 13124418,
            "unit": "ns",
            "extra": "gctime=0\nmemory=642888\nallocs=8379\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 471315,
            "unit": "ns",
            "extra": "gctime=0\nmemory=258000\nallocs=5320\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 789332,
            "unit": "ns",
            "extra": "gctime=0\nmemory=429624\nallocs=8847\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1233801,
            "unit": "ns",
            "extra": "gctime=0\nmemory=745016\nallocs=12626\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 3871624.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2421544\nallocs=22758\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 688303.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1145744\nallocs=15271\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 7725339,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2292896\nallocs=42626\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 8000012,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2792016\nallocs=52679\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 18864.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14320\nallocs=292\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 18830,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14320\nallocs=292\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 123372756,
            "unit": "ns",
            "extra": "gctime=0\nmemory=153160496\nallocs=2823819\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 82860791,
            "unit": "ns",
            "extra": "gctime=0\nmemory=6416024\nallocs=47240\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 9472447.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3005224\nallocs=50959\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "970980e9875c2fdc59cbaef2382b6cc9fcaae833",
          "message": "Merge pull request #565 from QuantumEngineeredSystems/feat/monorepo-migration\n\nMonorepo migration: consolidate QuestBase, HarmonicBalance, and HarmonicSteadyState",
          "timestamp": "2026-12-28T23:01:38+01:00",
          "tree_id": "ef618035fdfa69989859d819dbb6f87ab0f4c00c",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/970980e9875c2fdc59cbaef2382b6cc9fcaae833"
        },
        "date": 1798496654273,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 3194862,
            "unit": "ns",
            "extra": "gctime=0\nmemory=658016\nallocs=9339\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 740030.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=259088\nallocs=5335\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 1131303.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=430488\nallocs=8861\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1623830,
            "unit": "ns",
            "extra": "gctime=0\nmemory=745880\nallocs=12640\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 4802241,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2422408\nallocs=22772\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 917007,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1164640\nallocs=15496\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 6205053,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2300464\nallocs=42759\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 6472033,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2799584\nallocs=52812\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 23373.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14640\nallocs=300\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 23354,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14640\nallocs=300\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 155148069,
            "unit": "ns",
            "extra": "gctime=0\nmemory=150837424\nallocs=2823322\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 130809228,
            "unit": "ns",
            "extra": "gctime=0\nmemory=6419488\nallocs=47243\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 16414398,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3571952\nallocs=64885\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "f6217cdf91b861d998fb1c215df89c3fd7d91b49",
          "message": "Clean up and simplify HarmonicSteadyState naming, concrete types, and helpers (#578)",
          "timestamp": "2026-12-29T11:22:53+01:00",
          "tree_id": "b121914e1055b87e537b5b1c2ba7adf767053eba",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/f6217cdf91b861d998fb1c215df89c3fd7d91b49"
        },
        "date": 1798541101798,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 3579101,
            "unit": "ns",
            "extra": "gctime=0\nmemory=659168\nallocs=9399\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 637602,
            "unit": "ns",
            "extra": "gctime=0\nmemory=250800\nallocs=5080\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 964994,
            "unit": "ns",
            "extra": "gctime=0\nmemory=413224\nallocs=8330\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1509748,
            "unit": "ns",
            "extra": "gctime=0\nmemory=728232\nallocs=12055\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 5106740,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2404056\nallocs=22111\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 1046579.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1179872\nallocs=16146\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 7977225,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1485488\nallocs=25908\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 8203452,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1640864\nallocs=27374\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 26125,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14832\nallocs=302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 26116,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14832\nallocs=302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 67077995.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=53098112\nallocs=898170\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 127690399.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=6420408\nallocs=47263\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 16509981.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3572992\nallocs=64913\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "a9925620a9df78b36bc462cc7d3ce1607c73e271",
          "message": "Simplify QuestBase internals (#580)\n\nSimplify QuestBase symbolic and linear-solve internals",
          "timestamp": "2026-12-29T16:01:34+01:00",
          "tree_id": "b73d5964ee2b06863dc896eda6bb772ae01d865c",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/a9925620a9df78b36bc462cc7d3ce1607c73e271"
        },
        "date": 1798557476951,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 2283614,
            "unit": "ns",
            "extra": "gctime=0\nmemory=659024\nallocs=9395\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 373047.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=245760\nallocs=5032\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 627521.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=409544\nallocs=8294\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1049736,
            "unit": "ns",
            "extra": "gctime=0\nmemory=724552\nallocs=12019\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 3564167,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2400376\nallocs=22075\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 690879.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1179744\nallocs=16142\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 6753809,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1485168\nallocs=25898\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 7033114,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1640544\nallocs=27364\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 21624,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14832\nallocs=302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 21646,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14832\nallocs=302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 43752641,
            "unit": "ns",
            "extra": "gctime=0\nmemory=53097184\nallocs=898149\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 75749833,
            "unit": "ns",
            "extra": "gctime=0\nmemory=6420120\nallocs=47254\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 10354355,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3572128\nallocs=64892\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "f06141e4e047ad64d9e8f7a1e9ff9d1af1f54885",
          "message": "Simplify HarmonicBalance src internals (#581)",
          "timestamp": "2026-12-29T16:01:39+01:00",
          "tree_id": "53b4ac95f49905e4de605f594f3b90a42014a16a",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/f06141e4e047ad64d9e8f7a1e9ff9d1af1f54885"
        },
        "date": 1798557534676,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 2267614.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=658944\nallocs=9393\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 395408,
            "unit": "ns",
            "extra": "gctime=0\nmemory=245824\nallocs=5034\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 645407.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=408744\nallocs=8283\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1065769,
            "unit": "ns",
            "extra": "gctime=0\nmemory=714584\nallocs=11950\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 3793632.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2357288\nallocs=21998\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 713597,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1179600\nallocs=16139\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 7201840.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1485120\nallocs=25897\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 7482709,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1640496\nallocs=27363\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 19261,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14832\nallocs=302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 19188,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14832\nallocs=302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 44711984,
            "unit": "ns",
            "extra": "gctime=0\nmemory=53077328\nallocs=897743\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 81774437,
            "unit": "ns",
            "extra": "gctime=0\nmemory=6420120\nallocs=47254\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 10873184,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3571504\nallocs=64884\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "orjan.ameye@hotmail.com",
            "name": "Orjan Ameye",
            "username": "oameye"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "d81f13f86f883bb44c5141ce2baf4b6f2ad674fc",
          "message": "Simplify HarmonicSteadyState internals (#582)\n\nSimplify HarmonicSteadyState internals and fix edge-case bugs",
          "timestamp": "2026-12-29T17:16:11+01:00",
          "tree_id": "ff1f42d235c30815edca44254b92975dbfec046e",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/d81f13f86f883bb44c5141ce2baf4b6f2ad674fc"
        },
        "date": 1798562469748,
        "tool": "julia",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 2136937,
            "unit": "ns",
            "extra": "gctime=0\nmemory=658880\nallocs=9391\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 480939.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=244080\nallocs=4972\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 713494,
            "unit": "ns",
            "extra": "gctime=0\nmemory=406488\nallocs=8206\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1124914,
            "unit": "ns",
            "extra": "gctime=0\nmemory=711912\nallocs=11860\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 3976216,
            "unit": "ns",
            "extra": "gctime=0\nmemory=2354264\nallocs=21897\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 783710,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1179568\nallocs=16141\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 5142292.5,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1479728\nallocs=25672\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 5492800,
            "unit": "ns",
            "extra": "gctime=0\nmemory=1634976\nallocs=27134\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 24957,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14832\nallocs=302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 24897,
            "unit": "ns",
            "extra": "gctime=0\nmemory=14832\nallocs=302\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 55346920,
            "unit": "ns",
            "extra": "gctime=0\nmemory=53090176\nallocs=897907\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 107701571,
            "unit": "ns",
            "extra": "gctime=0\nmemory=6412864\nallocs=47063\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 13954260,
            "unit": "ns",
            "extra": "gctime=0\nmemory=3564000\nallocs=64646\nparams={\"evals\":1,\"evals_set\":false,\"gcsample\":false,\"gctrial\":true,\"memory_tolerance\":0.01,\"overhead\":0,\"samples\":10000,\"seconds\":10,\"time_tolerance\":0.05}"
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
          "id": "c12c8a4eac4e5193b74d04c57195ea12dd18c858",
          "message": "Optimize and modernize CI workflows (caching, sharding, benchmarks, parallel docs) (#583)\n\n* Optimize GitHub Actions CI workflows and parallelize docs examples\n\n- Pin JULIA_CPU_TARGET=generic;haswell,-rdrnd,clone_all across Tests, JET,\n  Benchmarks, and Documentation workflows so restored pkgimages are reused\n  across heterogeneous ubuntu-latest Intel/AMD runners.\n- Replace julia-actions/cache@v3 with actions/cache/restore@v6 and save@v6\n  (excluding ~/.julia/registries), saving only on main or on a PR cache miss\n  to prevent saturating the 10 GB GitHub Actions cache limit.\n- Set JULIA_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, and OMP_NUM_THREADS=1 to\n  eliminate worker thread oversubscription.\n- Shard HarmonicSteadyState tests (HSS_SHARD=1/2 and 2/2), run PR tests with\n  coverage=false so PRs share main's non-coverage pkgimage cache, and run a\n  dedicated coverage job on main uploading full Codecov coverage.\n- Remove unused heavy test, benchmark, and docs dependencies (JET, Documenter,\n  LinearSolve from test projects; 8 unused packages from benchmarks;\n  NonlinearSolve and FunctionWrappers from docs), and run JET in a minimal\n  isolated environment via scripts/run_jet.jl.\n- Lower benchmark sampling duration in benchmarks/KPO.jl from 10s to 3s.\n- Parallelize Literate example execution across 4 isolated workers before\n  makedocs (matching SecondQuantizedAlgebra.jl), with headless GR/Plots setup\n  and Latexify loaded in the Literate sandbox for PlotsExt.\n\n* Upgrade CI workflows to match SQA, PIMC, and GraphCombinations patterns\n\n- Replace single-side Benchmarks.yml with same-runner Base vs Head PR\n  comparison (Benchmark.yml with reverse-order confirmation of flagged\n  regressions) and ordered main history tracking (BenchmarkStart.yml +\n  BenchmarkTracking.yml), backed by benchmarks/run.jl, compare.jl, and\n  benchmarks.jl plus a `make benchmark` target.\n- Upgrade Format.yml to PR-only with path/event filters, draft skip, and\n  cached @juliaformatter environment.\n- Upgrade SpellCheck.yml with event-type filters, concurrency cancellation,\n  timeout, and persist-credentials=false.\n- Upgrade dorny/paths-filter to v4 in Tests.yml and JET.yml, add PR event\n  type filters to Tests.yml, and upload coverage lcov artifacts on main.\n\n* Address CI audit findings across workflows, scripts, docs, and benchmarks\n\n- Add scripts/run_jet.jl to JET.yml dorny/paths-filter filters and cache\n  hashFiles; tighten HSS JET trigger to QuestBase/HSS changes only.\n- Guard BenchmarkTracking.yml cache save with cache-hit != 'true' to avoid\n  multi-commit key collisions, and align its git rev-list pathspec with\n  BenchmarkStart.yml.\n- Seed Format.yml's @juliaformatter cache on main pushes and guard cache\n  saves cleanly; add --startup-file=no to Format.yml Julia invocations.\n- Remove leftover actions:write permissions where actions/cache@v6 does not\n  need them, add explicit contents:read on plan/typos jobs, drop pull_request\n  branches:['main'] filters so stacked PRs run CI, and standardize on fromJSON.\n- Fix docs/make.jl CI/DRAFT defaults and Makefile `make docs` (avoid\n  Pkg.develop mutation and accidental deploydocs when GITHUB_TOKEN is set),\n  handle bare String entries in filter_existing_pages, normalize `# hide` in\n  docs/run_literate_example.jl, and use explicit imports in helper scripts.\n- Harden HSS_SHARD parsing in lib/HarmonicSteadyState/test/runtests.jl,\n  add explicit Dates stdlib dep in benchmarks/Project.toml, validate paired\n  --confirm-base/--confirm-head flags in benchmarks/compare.jl, and prune\n  remaining unused deps in test/docs Project.toml files.\n\n* Raise Tests cold-start timeout to 45m and tune docs Literate worker threading\n\n- Increase Tests.yml test job timeout from 30m to 45m so cold cache misses\n  on HarmonicSteadyState precompilation do not time out before saving cache.\n- Run Literate docs examples with 2 workers x 2 threads\n  (DOCUMENTER_LITERATE_WORKERS=2, DOCUMENTER_LITERATE_THREADS=2) and start\n  cumulants_KPO.jl and state_dependent_perturbation.jl first so HomotopyContinuation\n  path tracking parallelizes across threads without idling workers.",
          "timestamp": "2026-12-29T19:07:08Z",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/c12c8a4eac4e5193b74d04c57195ea12dd18c858"
        },
        "date": 1798572914686,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 3496930,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=590000\nallocs=8516\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 669484,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=244704\nallocs=4999\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 963435,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=407080\nallocs=8231\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1467789,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=712504\nallocs=11885\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 4634430,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=2354952\nallocs=21923\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 970467.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1179568\nallocs=16141\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 4420077,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1481520\nallocs=25784\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 4636262,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1636768\nallocs=27246\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 23985,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=15088\nallocs=309\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 24035,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=15088\nallocs=309\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 65814292,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=53094176\nallocs=897931\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 129300586,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=6412800\nallocs=47062\ncpu=AMD EPYC 7763 64-Core Processor"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 16578171,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=3564304\nallocs=64671\ncpu=AMD EPYC 7763 64-Core Processor"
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
          "id": "7775e7ecf6fd1b595f50e863ba245def329ecc84",
          "message": "Cut HarmonicSteadyState cold TTFX and eliminate __init__ compilation (#585)\n\n* Cut HarmonicSteadyState cold TTFX and eliminate __init__ compilation\n\nAdd @noinline barriers on @nospecialize outer entry points, replace per-function error hint closures with a concrete callable struct, and replace the stale precompile pipeline with a lean 2-point Duffing workload.\n\n- extension_functions.jl & HarmonicSteadyState.jl: replace the 7 anonymous closures in __init__() with a concrete ExtensionErrorHint struct, dropping __init__() compilation from 9.3 ms (98.5%) to 0.0 ms and cutting own load time from 243 ms to 117 ms.\n- solve.jl, Problem.jl, utils.jl: add @noinline to @nospecialize outer entry points (get_steady_states, HomotopyContinuationProblem, to_ordered_dict) and dispatch directly to solve_eom_steady_states / build_problem so callers with arbitrary Pair/Tuple parameter specs do not inline and re-infer the entire pipeline (~986 ms saved on first call).\n- precompile.jl: replace the stale 14-argument precompile closure (which had outdated 3-arg solve_solutions and 9-arg Result arities) with a minimal 2-point Duffing @compile_workload covering WarmUp, Pointwise(Polyhedral), transform_solutions, and show.\n\n* Move symbolic Duffing setup into @setup_workload\n\n* Keep precompile flat while cutting .so size and isolating non-Float64 paths",
          "timestamp": "2026-12-30T16:18:22Z",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/7775e7ecf6fd1b595f50e863ba245def329ecc84"
        },
        "date": 1798648365883,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 2651550,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=590000\nallocs=8516\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 480598,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=244704\nallocs=4999\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 724558.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=407080\nallocs=8231\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1137217,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=712504\nallocs=11885\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 3883767,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=2354856\nallocs=21922\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 785168,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1179568\nallocs=16141\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 3274778,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1481520\nallocs=25784\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 3425151,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1636768\nallocs=27246\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 21021,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=15088\nallocs=309\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 18006,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=15088\nallocs=309\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 54550831.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=53094240\nallocs=897931\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 103974964,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=6412800\nallocs=47062\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 13748554,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=3564256\nallocs=64671\ncpu=AMD EPYC 9V74 80-Core Processor"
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
          "id": "31d5775cb04c80a7e544c79d78ab3ee6b3ef2a13",
          "message": "Isolate cold Krylov/HSS fallback branches, deduplicate transform_solutions, and precompile HSS constructors (#586)",
          "timestamp": "2026-12-30T16:18:22Z",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/31d5775cb04c80a7e544c79d78ab3ee6b3ef2a13"
        },
        "date": 1798648628083,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 2732770.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=589824\nallocs=8509\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 477426,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=244704\nallocs=4999\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 727521,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=407992\nallocs=8264\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1139264,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=713416\nallocs=11918\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 3883552,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=2355768\nallocs=21955\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 764731,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1178672\nallocs=16085\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 3246825.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1481520\nallocs=25784\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 3358867,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1636768\nallocs=27246\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 17907,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=15088\nallocs=309\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 18117,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=15088\nallocs=309\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 54064156.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=53094480\nallocs=897931\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 102789091.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=6412800\nallocs=47062\ncpu=AMD EPYC 9V74 80-Core Processor"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 13539651,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=3564416\nallocs=64671\ncpu=AMD EPYC 9V74 80-Core Processor"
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
          "id": "a60e3f3093407b04c743008e772e5a6d3d4114c6",
          "message": "Add strict same-runner A/B four-timing CI gate (#588)",
          "timestamp": "2026-12-30T16:18:23Z",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/a60e3f3093407b04c743008e772e5a6d3d4114c6"
        },
        "date": 1798648912771,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 3223955,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=589824\nallocs=8509\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 503773,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=244704\nallocs=4999\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 878380,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=407992\nallocs=8264\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1440250,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=713416\nallocs=11918\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 4924968,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=2355768\nallocs=21955\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 971633.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1178672\nallocs=16085\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 3765007.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1481520\nallocs=25784\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 3897674.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1636768\nallocs=27246\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 24091,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=15088\nallocs=309\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 24091,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=15088\nallocs=309\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 59327193.5,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=53093920\nallocs=897932\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 109602378,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=6412800\nallocs=47062\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 14396046,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=3564192\nallocs=64672\ncpu=INTEL(R) XEON(R) PLATINUM 8573C"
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
          "id": "25a10f675a10da1e430864426027ed392190b072",
          "message": "Add dedicated Quality CI workflow with hygiene, static, kernel, and JET gates (#589)",
          "timestamp": "2026-12-30T16:18:24Z",
          "url": "https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/commit/25a10f675a10da1e430864426027ed392190b072"
        },
        "date": 1798649288119,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "Classification/One Dimensional/Default classifications",
            "value": 4448344,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=589824\nallocs=8509\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          },
          {
            "name": "Construction/Harmonic Equation/One Frequency",
            "value": 591621,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=244704\nallocs=4999\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          },
          {
            "name": "Construction/Krylov Equation/Order 1",
            "value": 922975,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=407992\nallocs=8264\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          },
          {
            "name": "Construction/Krylov Equation/Order 2",
            "value": 1466432,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=713416\nallocs=11918\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          },
          {
            "name": "Construction/Krylov Equation/Order 3",
            "value": 5000504,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=2355768\nallocs=21955\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          },
          {
            "name": "Construction/Problem/HomotopyContinuationProblem",
            "value": 1004058,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1178672\nallocs=16085\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          },
          {
            "name": "Linear response/Harmonic frame/Noise spectrum",
            "value": 4364706,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1481520\nallocs=25784\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          },
          {
            "name": "Linear response/Lab frame/Noise spectrum",
            "value": 4527249,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=1636768\nallocs=27246\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          },
          {
            "name": "Sorting/One dimensional/Hilbert sorting",
            "value": 25152,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=15088\nallocs=309\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          },
          {
            "name": "Sorting/One dimensional/Nearest-neighbor sorting",
            "value": 25155,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=15088\nallocs=309\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          },
          {
            "name": "Steady states/Homotopy Problem/Polyhedral homotopy",
            "value": 65676773,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=53094496\nallocs=897932\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          },
          {
            "name": "Steady states/Homotopy Problem/Total degree homotopy",
            "value": 124747066,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=6412800\nallocs=47062\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          },
          {
            "name": "Steady states/Homotopy Problem/Warm up method",
            "value": 16383966,
            "unit": "ns",
            "extra": "gctime=0.0\nmemory=3564208\nallocs=64672\ncpu=Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz"
          }
        ]
      }
    ]
  }
}