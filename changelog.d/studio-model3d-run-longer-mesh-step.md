# Fixed

## English

- `simcase`: **A Studio 3D run says "taking longer than the estimate" in its mesh step only (experimental).** A run's expected time is the estimate of its mesh step, but the flag compared it with the whole run's elapsed time, so a run in its solve step could be flagged although its mesh had kept to the estimate. The flag is now set only while the run meshes. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D 실행이 메시 단계에서만 "taking longer than the estimate"라고 말합니다(실험적).** 실행의 예상 시간은 메시 단계의 추정인데 표시는 실행 전체의 경과 시간과 비교했으므로, 메시가 추정을 지켰어도 풀이 단계의 실행에 표시가 붙을 수 있었습니다. 이제 실행이 메시하는 동안에만 표시합니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
