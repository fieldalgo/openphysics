# Fixed

## English

- `simcase`: **In Studio's 3D view, a run without its surface map shows its positions in its model's length unit, not µm.** The Results list and the run pane used to fall back to µm when a run had no map (a values-only run), even for a metre-unit model. They now take the unit from the run document's component, and the pane says *Recompute this run to show its surface map.* next to the existing *Recompute this run to cut, probe or export CSV.* [3D models in browser recovery](docs/packages/simcase/workspace.md#3d-models-in-browser-recovery-store-and-capture).

## 한국어

- `simcase`: **Studio 3D 보기에서 표면 맵이 없는 실행은 위치를 µm가 아닌 모델의 길이 단위로 보입니다.** Results 목록과 실행 창은 맵이 없는 실행(값만 실행)에서 미터 단위 모델이라도 µm로 되돌아갔습니다. 이제 실행 문서의 구성 요소에서 단위를 가져오고, 창은 기존 *Recompute this run to cut, probe or export CSV.* 옆에 *Recompute this run to show its surface map.*이라고 알립니다. [브라우저 복구의 3D 모델](packages/simcase/workspace.md#브라우저-복구의-3d-모델저장소와-캡처).
