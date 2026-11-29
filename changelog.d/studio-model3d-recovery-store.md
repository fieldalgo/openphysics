# Added

## English

- `simcase`: **Studio's browser recovery has a store and a capped capture for the 3D model (slice R1; not wired to the tab yet).** The 3D record lives in the same database, store and version under its own keys, `model3d` and `model3d-earlier` (at most three), and keeps the 3D session text exactly as Save writes it; the optical and multiphysics recovery never reads these keys and the 3D store never touches `latest` or `earlier` (`indexedNotebookStore` takes the key pair as an option, today's by default). Over 16 MiB the maps are kept while they fit, the run shown in Results first and then the newest, and the other runs are written in the values-only form of `thermal-steady3d-run-v1`; over the limit even values-only, nothing is written. No file format changes. [3D models in browser recovery](docs/packages/simcase/workspace.md#3d-models-in-browser-recovery-store-and-capture).

## 한국어

- `simcase`: **Studio 브라우저 복구에 3D 모델용 저장소와 한도를 지키는 캡처가 생겼습니다(조각 R1, 아직 탭에 연결되지 않음).** 3D 기록은 같은 데이터베이스·저장소·버전의 자기 키 `model3d`와 `model3d-earlier`(최대 세 개)에 있고, Save가 쓰는 3D 세션 텍스트를 그대로 보관합니다. 광학·다중물리 복구는 이 키를 읽지 않고 3D 저장소는 `latest`나 `earlier`를 건드리지 않습니다(`indexedNotebookStore`가 키 쌍을 선택 사항으로 받으며 기본값은 지금의 키입니다). 16 MiB를 넘으면 들어가는 동안 맵을 남기되 Results에 보이는 실행을 먼저, 그다음 최신 실행을 남기고, 나머지 실행은 `thermal-steady3d-run-v1`의 값만 형식으로 씁니다. 값만으로도 한도를 넘으면 아무것도 쓰지 않습니다. 파일 형식은 바뀌지 않습니다. [브라우저 복구의 3D 모델](packages/simcase/workspace.md#브라우저-복구의-3d-모델저장소와-캡처).
