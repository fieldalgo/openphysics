# Added

## English

- `simcase`: **Studio keeps the 3D model in browser recovery (experimental).**
  - A second automatic save writes the 3D model and its runs under keys of their own, 0.7 s after a committed change, once the model has a run or an edit since it was opened. It writes Save's session text; the format is unchanged.
  - The footer reads *3D model · not saved to a file · kept for recovery in this browser*. **Workspace tools › Restore 3D model from this browser** opens the kept copy without meshing or running (*Restored Via in a layer stack (3D heat) (2 runs) from this browser, not recomputed.*).
  - A tab opened with Open in a new tab reads and writes no 3D record. Replace's question now says *Browser recovery keeps its last copy; Workspace tools › Restore 3D model from this browser brings it back.*

  [3D models in browser recovery](docs/packages/simcase/workspace.md#3d-models-in-browser-recovery-store-and-capture).

## 한국어

- `simcase`: **Studio가 3D 모델을 브라우저 복구에 보관합니다(실험적).**
  - 둘째 자동 저장이, 모델이 열린 뒤 실행이나 편집이 있으면 확정된 변경 0.7초 뒤에 3D 모델과 그 실행을 자기 키로 씁니다. Save의 세션 텍스트를 쓰며 형식은 바뀌지 않습니다.
  - 바닥글은 *3D model · not saved to a file · kept for recovery in this browser*로 읽힙니다. **Workspace tools › Restore 3D model from this browser**는 보관한 사본을 메시나 실행 없이 엽니다(*Restored Via in a layer stack (3D heat) (2 runs) from this browser, not recomputed.*).
  - Open in a new tab으로 연 탭은 3D 기록을 읽지도 쓰지도 않습니다. Replace의 질문은 이제 *Browser recovery keeps its last copy; Workspace tools › Restore 3D model from this browser brings it back.*라고 말합니다.

  [브라우저 복구의 3D 모델](packages/simcase/workspace.md#브라우저-복구의-3d-모델저장소와-캡처).
