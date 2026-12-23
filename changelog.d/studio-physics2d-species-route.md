# Added

## English

- Studio: the 2D physics routes run `species.transport2d`, steady or in time, on the same mesh and with the same solve as `simcase.run` (the record keeps the SHA-256 of every result array): one field per species, the reaction rates and heat when steady, the flow's pressure and velocity with a flow block, one boundary row per boundary and species from the kind's balance, the species' total amounts over time, and a record in time over 8 MB refused before the solve. [Studio: 2D physics](docs/packages/simcase/workspace.md#2d-physics).

## 한국어

- Studio: 2D 물리 경로가 `species.transport2d`를 정상 또는 시간에 따라 `simcase.run`과 같은 메시, 같은 풀이로 돌립니다(기록에는 결과 배열마다 SHA-256이 남습니다). 화학종마다 장 하나, 정상일 때 반응 속도와 반응열, 유동 블록이 있으면 유동의 압력과 속도, 종류의 수지에서 얻은 경계와 화학종마다 경계 행 하나, 시간에 따른 화학종의 총량을 주고, 8 MB를 넘는 시간 기록은 풀기 전에 거절합니다. [Studio: 2D 물리](packages/simcase/workspace.md#2d-물리).
