# Fixed

## English

- galerkin, simcase: **`reaction_enthalpy` on a surface reaction is refused** instead of being accepted and ignored. The reaction heat `heat_source_density` comes from volume reactions only; a surface reaction's heat would be a boundary heat flux, which neither the solver nor `species.transport2d` reports.

## 한국어

- galerkin, simcase: **표면 반응의 `reaction_enthalpy`를 거부합니다.** 전에는 받아들이고 무시했습니다. 반응열 `heat_source_density`는 부피 반응에서만 나옵니다. 표면 반응의 열은 경계 열유속이 되는데, 해석기도 `species.transport2d`도 이를 보고하지 않습니다.
