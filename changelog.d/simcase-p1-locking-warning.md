# Changed

## English

- `simcase`: **`mechanics.elasticity3d` and `mechanics.modes3d` warn when linear tetrahedra are too few for a slender body (`W-P1-LOCKING`).** A body that reaches at least two thicknesses from its supports with fewer than six elements across the thickness is reported before the solve, at `mesh.element_size`, with the size that would do and what solves the problem without locking. Such runs gave deflections up to 76 % too small and frequencies up to 93 % too high without a word. `physics.<name>.accept` acknowledges it; `simcase run --strict` now exits 3 on such a document otherwise. Result arrays are unchanged; `summary.json` gains the diagnostic. [Rule and what it misses](docs/packages/simcase/mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending).

## 한국어

- `simcase`: **가늘거나 얇은 물체에 선형 사면체가 모자라면 `mechanics.elasticity3d`와 `mechanics.modes3d`가 경고합니다(`W-P1-LOCKING`).** 받침에서 두께의 2배 이상 뻗고 두께에 걸친 요소가 6개보다 적은 물체를 풀이 전에 `mesh.element_size`에서 알리고, 알맞은 크기와 잠기지 않는 방법을 적습니다. 지금까지 이런 실행은 처짐을 76 %까지 작게, 진동수를 93 %까지 높게 내면서 아무 말도 하지 않았습니다. `physics.<name>.accept`로 인정하며, 인정하지 않으면 `simcase run --strict`는 이런 문서에서 이제 3으로 끝납니다. 결과 배열은 그대로이고 `summary.json`에 진단이 더해집니다. [규칙과 놓치는 경우](packages/simcase/mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고).
