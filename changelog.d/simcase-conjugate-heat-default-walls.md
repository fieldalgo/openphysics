# Fixed

## English

- `simcase`: **`thermal.conjugate2d` and `thermal.conjugate3d` close a fluid face that no flow key names, as their page says.** The runs left it open: of the water entering a 2 mm channel on a copper plate, 49 % left through the unnamed walls (3D; 0.036 Pa pressure drop instead of 1.36), without a warning. Such a face is now a no-slip wall, `I-DEFAULT-BOUNDARY` names it, and an inlet without any `flow.traction` is refused. **Results change** for documents with unnamed fluid faces; a zero `flow.traction` keeps a face open. The shipped examples name every face and do not change. [Conjugate heat](docs/packages/simcase/conjugate_heat.md).

## 한국어

- `simcase`: **`thermal.conjugate2d`와 `thermal.conjugate3d`가 유동 조건이 없는 유체 면을 문서에 적힌 대로 닫습니다.** 실행은 이 면을 열어 두었습니다. 구리판 위 2 mm 물 통로에서 들어온 물의 49 %가 이름 없는 벽으로 경고 없이 빠져나갔습니다(3D, 압력 강하 1.36 Pa 대신 0.036 Pa). 이제 이런 면은 미끄럼 없는 벽이고, `I-DEFAULT-BOUNDARY`가 이름을 알리며, `flow.traction`이 하나도 없는 입구는 거부합니다. 이름 없는 유체 면이 있는 문서는 **결과가 바뀝니다**. 0인 `flow.traction`을 적으면 면이 열린 채로 남습니다. 제공하는 예제는 모든 면에 조건이 있어 바뀌지 않습니다. [복합 열전달](packages/simcase/conjugate_heat.md).
