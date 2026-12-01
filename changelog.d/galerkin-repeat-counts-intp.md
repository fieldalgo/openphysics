# Fixed

## English

- `galerkin`: **the triangle-mesh validation works where the platform index type is 32-bit (the browser runtime, wasm32).** `overlap_pairs` and the hanging-node test in `galerkin.core.triangles` passed 64-bit repeat counts to `np.repeat`, which accepts only counts that cast safely to the platform index type. Under Pyodide every solve that validates its triangle mesh, `solve_electrostatics` and `capacitance_matrix` among them, stopped with "Cannot cast array data from dtype('int64') to dtype('int32') according to the rule 'safe'". Both now pass counts of the platform index type, as meshine's `refine` does. Results on 64-bit platforms are unchanged (the type is the same there). Found by the [browser-runtime smoke check](docs/development.md#what-ci-runs).

## 한국어

- `galerkin`: **플랫폼 색인 형식이 32비트인 곳(브라우저 런타임, wasm32)에서 삼각형 메시 검증이 동작합니다.** `galerkin.core.triangles`의 `overlap_pairs`와 매달린 노드 검사가 64비트 반복 횟수를 `np.repeat`에 넘겼는데, `np.repeat`은 플랫폼 색인 형식으로 안전하게 바뀌는 횟수만 받습니다. 그래서 Pyodide에서는 `solve_electrostatics`와 `capacitance_matrix`를 포함해 삼각형 메시를 검증하는 모든 풀이가 "Cannot cast array data from dtype('int64') to dtype('int32') according to the rule 'safe'"로 멈췄습니다. 이제 둘 다 meshine의 `refine`처럼 플랫폼 색인 형식의 횟수를 넘깁니다. 64비트 플랫폼의 결과는 그대로입니다(그곳에서는 같은 형식입니다). [브라우저 런타임 스모크 검사](development.md#ci가-돌리는-것)가 찾았습니다.
