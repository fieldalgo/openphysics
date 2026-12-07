# Added

## English

- `simcase`: **`joule.steady3d` takes `iteration.method: "newton"`** with a temperature-dependent conductivity (it was refused): the same stopping test as Picard, so the same accuracy, in a few states (4 against Picard's 36 on the validation bar). A Newton document takes no `relaxation_factor`, and its summary adds `"iteration_method": "newton"`; Picard documents are unchanged. [3D Joule heating](docs/packages/simcase/joule_steady3d.md#temperature-dependent-conductivity).

## 한국어

- `simcase`: **`joule.steady3d`가 온도 의존 전도도에서 `iteration.method: "newton"`을 받습니다**(전에는 거부). 멈춤 시험이 Picard와 같으므로 정확도도 같고, 몇 개 상태 만에 끝납니다(검증 막대에서 Picard 36회 대비 4개 상태). Newton 문서는 `relaxation_factor`를 받지 않고, summary에 `"iteration_method": "newton"`이 더해집니다. Picard 문서는 그대로입니다. [3D 줄 발열](packages/simcase/joule_steady3d.md#온도-의존-전도도).
