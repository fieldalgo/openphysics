# Added

## English

- CI: **main pushes run the curved, footprint, ring and surface-estimate checks in full.** Seven main-only jobs run what pull requests sample: G1c on all 200 sets with P6 and X1 (`geometry3d-full-g1c-curved`), G1-L on all 200 footprint-layer sets (`geometry3d-full-footprint`), the nested sampled surfaces in two jobs (`geometry3d-full-rings-gaps`, `-rings-reproduction`) and the surface estimate's band in three (`geometry3d-full-surface-spheres`, its longest row alone, `-surface-hold-out` and `-surface-rest`); D1′, Studio's answers on the seven curved documents, joins `geometry3d-full-curved-builders`. Each job checks in its JUnit report that exactly its tests ran, and the gate needs all of them. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **main push가 곡면, footprint, 고리, 표면 추정 검사를 전부 돌립니다.** main 전용 job 일곱 개가 pull request가 표본만 돌리는 것을 전부 돌립니다. G1c 200개 전체와 P6, X1(`geometry3d-full-g1c-curved`), footprint 층 G1-L 200개 전체(`geometry3d-full-footprint`), 중첩 표본 표면을 job 두 개에서(`geometry3d-full-rings-gaps`, `-rings-reproduction`), 표면 추정 band를 job 세 개에서(`geometry3d-full-surface-spheres`는 가장 긴 행만, `-surface-hold-out`, `-surface-rest`) 돌립니다. 곡면 문서 일곱 개에 대한 Studio의 답 D1′는 `geometry3d-full-curved-builders`에 들어갑니다. 각 job은 JUnit 보고서에서 자기 시험이 정확히 돌았는지 확인하고, gate는 이 job을 모두 요구합니다. [개발 안내](development.md#ci가-돌리는-것).
