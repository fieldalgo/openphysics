# Added

## English

- `simcase`: a multiphysics sweep solves again only what changed. The mesh of a physics and the flow over a cooled part are used again when all they are made from is the same, byte for byte, as at the last point, so a voltage solves the flow once. `simcase run --workers N` and `multiphysics.run(doc, outdir=…, workers=N)` solve the points in N processes, fewer where the memory is short. The points stay those of the single documents, bit for bit, and without `workers` they run one after another as before. The progress events name their point, and a stopped sweep keeps its finished points. See [sweeps](docs/packages/simcase/multiphysics_document.md#sweeps-one-value-several-points).

## 한국어

- `simcase`: 다중물리 sweep이 달라진 것만 다시 풉니다. 물리의 메시와 식힌 부품 위의 유동은 그것을 만드는 모든 것이 바로 앞 지점과 바이트까지 같으면 다시 쓰므로, 전압을 바꾸면 유동을 한 번만 풉니다. `simcase run --workers N`과 `multiphysics.run(doc, outdir=…, workers=N)`은 프로세스 N개로 지점을 풀고, 메모리가 모자라면 수를 줄입니다. 지점은 여전히 단일 문서와 비트까지 같고, `workers`가 없으면 전처럼 하나씩 풉니다. 진행 알림에 지점 번호가 있고, 멈춘 sweep은 끝난 지점을 남깁니다. [sweep](packages/simcase/multiphysics_document.md#sweep-값-하나-여러-지점)을 보십시오.
