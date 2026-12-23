# Changed

## English

- `simcase`: **`thermal.buoyant2d` keeps an engine warning that has no code of its own.** A warning of `galerkin.buoyant_flow` whose first words have no diagnostic code here was an internal error that stopped the run; it is now the new warning `W-BUOYANT-ENGINE` at `physics.<n>`, with the engine's text, and the run succeeds. The known warnings keep their codes. See [buoyant flow documents](docs/packages/simcase/buoyant_flow.md).

## 한국어

- `simcase`: **`thermal.buoyant2d`가 자기 코드가 없는 엔진 경고를 남깁니다.** 첫 단어에 해당하는 진단 코드가 없는 `galerkin.buoyant_flow`의 경고는 실행을 멈추는 내부 오류였습니다. 이제 엔진의 글을 담은 새 경고 `W-BUOYANT-ENGINE`을 `physics.<n>`에서 내고 실행은 성공합니다. 알려진 경고는 자기 코드를 그대로 씁니다. [부력 유동 문서](packages/simcase/buoyant_flow.md) 참고.
