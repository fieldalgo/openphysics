# Added

## English

- `simcase` Studio: **model3d session version 2 for time-dependent runs (T1, session).** A 3D model whose document or a run is `thermal.transient3d` is saved as model3d session version 2, with the record `thermal-transient3d-run-v1`. Every other model is saved as version 1, byte for byte as before. Version 1 refuses the new record and document in its own words, and a Studio before this one refuses version 2 (*newer than this Studio reads*). Browser recovery keeps a transient record values-only when its maps do not fit. [3D view, time dependent](docs/packages/simcase/studio_3d.md#time-dependent).

## 한국어

- `simcase` Studio: **시간 의존 실행을 위한 model3d 세션 버전 2(T1, 세션).** 문서나 실행 하나가 `thermal.transient3d`인 3D 모델은 기록 `thermal-transient3d-run-v1`과 함께 model3d 세션 버전 2로 저장합니다. 그 밖의 모델은 전처럼 바이트까지 같은 버전 1로 저장합니다. 버전 1은 새 기록과 문서를 자기 문구로 거부하고, 이보다 앞선 Studio는 버전 2를 거부합니다(*newer than this Studio reads*). 브라우저 복구는 지도가 들어가지 않으면 과도 기록을 값만 둡니다. [3D 보기, 시간 의존](packages/simcase/studio_3d.md#시간-의존).
