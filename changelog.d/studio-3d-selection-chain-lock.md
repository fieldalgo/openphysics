# Fixed

## English

- Studio: in the 3D workspace every selection reached from a fixed-temperature key through selection names belongs to that fixed temperature (*inner belongs to Fixed temperature 3 (through lid); …*), so a face cannot reach a second fixed temperature through a chain; and a selection still in use (named by another selection, or by a key of the heat entry's `prescribed_temperature`, `inward_heat_flux` or `convection` map; a region-keyed map such as the heat source's is not a use) is not deleted: *inner is used by selection lid; remove that use first.* Before, a selection named by another was free to edit, and Delete removed a selection still in use, leaving a name that pointed at nothing. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- Studio: 3D 작업 공간에서 고정 온도 키에서 선택 이름을 따라 닿는 모든 선택은 그 고정 온도의 것이므로(*inner belongs to Fixed temperature 3 (through lid); …*), 면이 사슬을 거쳐 두 번째 고정 온도에 닿을 수 없습니다. 또 아직 쓰이는 선택(다른 선택, 또는 heat 항목의 `prescribed_temperature`, `inward_heat_flux`, `convection` 지도의 키가 가리키는 것; 열원처럼 영역을 키로 하는 지도는 쓰임이 아님)은 지우지 않습니다: *inner is used by selection lid; remove that use first.* 전에는 다른 선택이 가리키는 선택을 마음대로 편집할 수 있었고, Delete는 아직 쓰이는 선택을 지워 아무것도 가리키지 않는 이름을 남겼습니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
