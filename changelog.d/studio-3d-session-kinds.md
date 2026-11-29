# Fixed

## English

- `simcase` Studio: **a 3D model session whose document is of a kind this Studio does not run is refused.** Before, a version 2 session holding only such a document opened with a tree without physics, and only the run check said it could not run. Now every version is refused before anything opens, with or without runs, in words that name the kind and the kinds this Studio runs, for example *This model3d session holds a mechanics.thermoelastic3d document, which this Studio does not run; it runs thermal.steady3d, thermal.transient3d and joule.steady3d documents.* The kinds come from one table in the session module, a row per row of the server's run table. [Workspace, 3D models](docs/packages/simcase/workspace.md).

## 한국어

- `simcase` Studio: **이 Studio가 실행하지 않는 종류의 문서를 담은 3D 모델 세션을 거절합니다.** 전에는 그런 문서만 담은 버전 2 세션이 물리 없는 트리로 열리고, 실행 검사만 실행할 수 없다고 말했습니다. 이제는 어느 버전이든, 실행 기록이 있든 없든 무엇이든 열기 전에 거절하며, 그 종류와 이 Studio가 실행하는 종류를 말합니다. 예: *This model3d session holds a mechanics.thermoelastic3d document, which this Studio does not run; it runs thermal.steady3d, thermal.transient3d and joule.steady3d documents.* 종류는 세션 모듈의 표 하나에서 오며, 서버 실행 표의 행마다 한 행입니다. [작업 공간, 3D 모델](packages/simcase/workspace.md).
