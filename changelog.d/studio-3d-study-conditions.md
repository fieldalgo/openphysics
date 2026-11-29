# Added

## English

- Studio: the 3D model's **Study 1 · Steady** step lists in one line what Run solves: *Conditions: z0 at 300 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.*, each fixed temperature (including those added from a picked face) and each source as its density and region key, as the document writes them. It states no power: the power is the run's *Total heat source*, which the server computes on the mesh. The line reads the document's one `thermal.steady3d` physics entry whatever its key, as Run does. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- Studio: 3D 모델의 **Study 1 · Steady** 단계가 Run이 푸는 것을 한 줄로 보입니다: *Conditions: z0 at 300 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.*이며, 고정 온도마다(고른 면에서 더한 것 포함), 열원마다 문서가 쓴 그대로의 밀도와 영역 키를 적습니다. 발열량(W)은 적지 않습니다: 발열량은 서버가 메시에서 계산하는 실행의 *Total heat source*입니다. 이 줄은 Run처럼 문서의 `thermal.steady3d` 물리 항목 하나를 그 키와 상관없이 읽습니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
