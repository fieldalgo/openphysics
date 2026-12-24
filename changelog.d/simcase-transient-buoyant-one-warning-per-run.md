# Changed

## English

- `simcase`: **`thermal.transient_buoyant2d` gives an engine warning once per run.** The run is solved in chunks, one engine call each, and a warning given by several chunks appeared once per chunk. It is now one warning of its code and path: the engine's text without its step references, naming the steps of the chunks that gave it (`(in time steps 1–3 and 7–12)`) and, when their figures differ, whose figures the text gives. A warning of one chunk keeps the engine's text, its steps counted from the start of the run. See [transient buoyant flow documents](docs/packages/simcase/transient_buoyant_flow.md#diagnostics-and-errors).

## 한국어

- `simcase`: **`thermal.transient_buoyant2d`가 엔진 경고를 실행마다 한 번 냅니다.** 실행은 조각마다 엔진을 한 번 불러 푸는데, 여러 조각이 낸 경고가 조각마다 한 번씩 나왔습니다. 이제 그 코드와 경로의 경고 하나입니다: 걸음 참조를 뺀 엔진의 글에 그것을 낸 조각들의 걸음(`(in time steps 1–3 and 7–12)`)을 붙이고, 수치가 다르면 글이 누구의 수치를 주는지도 붙입니다. 한 조각의 경고는 엔진의 글 그대로이며 걸음은 실행의 처음부터 셉니다. [과도 부력 유동 문서](packages/simcase/transient_buoyant_flow.md#진단과-오류) 참고.
