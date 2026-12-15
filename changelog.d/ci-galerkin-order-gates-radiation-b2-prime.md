# Changed

## English

- CI: **the main-only job `galerkin-order-gates` also runs the all-levels row of the registered B2′ retry of transient 3D heat with `k(T)` and radiation** (`OPENPHYSICS_RADIATION3D_KT_GATES=1`; the finest level, 6,561 nodes and 1280 steps, about 460 s on one core). Its limit rises from 150 to 170 minutes. Pull request CI still runs the three coarser levels only; the order clause stays recorded as registered, not met, and the row gates the decreasing and finest clauses as before. [Development guide](docs/development.md).

## 한국어

- CI: **main 전용 job `galerkin-order-gates`가 `k(T)`와 복사를 함께 쓰는 과도 3D 열의 등록 재시도 B2′ 전 단계 행도 돌립니다**(`OPENPHYSICS_RADIATION3D_KT_GATES=1`; 가장 고운 단계는 절점 6,561개, 1280걸음, 한 코어 약 460 s). 한도는 150분에서 170분으로 오릅니다. pull request CI는 여전히 더 거친 세 단계만 돌리고, 차수 조항은 등록했으나 미달로 남으며, 그 행은 전처럼 감소와 가장 고운 단계 조항을 판정합니다. [개발 안내](development.md).
