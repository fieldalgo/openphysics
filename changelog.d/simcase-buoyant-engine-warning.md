# Changed

## English

- `simcase`: **an engine warning without a code no longer stops a `thermal.buoyant2d` run.** A warning of `galerkin.buoyant_flow` that has no code of its own was a `RuntimeError`, which lost a finished solve. It is now the new general diagnostic `W-BUOYANT-ENGINE` at the physics entry, in the engine's own words. Every warning the engine is known to give keeps its own code, and results are unchanged. See [natural convection documents](docs/packages/simcase/buoyant_flow.md#diagnostics-and-errors).

## 한국어

- `simcase`: **코드가 없는 엔진 경고가 더는 `thermal.buoyant2d` 실행을 멈추지 않습니다.** 따로 정한 코드가 없는 `galerkin.buoyant_flow`의 경고는 `RuntimeError`였고, 그래서 끝난 풀이를 잃었습니다. 이제 새 일반 진단 `W-BUOYANT-ENGINE`이 되어 물리 항목에서 엔진의 문장 그대로 나옵니다. 엔진이 내는 것으로 알려진 경고는 모두 자기 코드를 그대로 쓰며, 결과는 바뀌지 않습니다. [자연 대류 문서](packages/simcase/buoyant_flow.md#진단과-오류) 참고.
