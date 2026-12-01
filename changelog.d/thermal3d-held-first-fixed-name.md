# Fixed

## English

- `simcase`: **`thermal.transient3d`, `joule.steady3d` and `mechanics.thermoelastic3d` name the first fixed name in document order when refusing a heat flux or convection on fixed faces.** When several `prescribed_temperature` names hold different faces of one heat flux or convection name, the refusal named whichever held a face met first in an unordered walk. In `thermal.transient3d`, with `via.top` and then `z1` fixed on the copper-via card and a convection on `domain.z1`, it read `domain.z1 names faces that z1 holds at a fixed temperature; …`. It now names `via.top`, the first in the document; code and path are unchanged. `joule.steady3d` gives this refusal from this release on (before, its solve refused such a document at `physics.<n>`), and it names the first fixed name in document order too. `mechanics.thermoelastic3d` gave this refusal before, naming the holder the same unordered way; it now names the first in the document as well. [3D transient heat](docs/packages/simcase/thermal_transient3d.md#keys).

## 한국어

- `simcase`: **`thermal.transient3d`, `joule.steady3d`, `mechanics.thermoelastic3d`가 고정 면의 열유속·대류를 거부할 때 문서 순서로 첫 고정 이름을 댑니다.** 여러 `prescribed_temperature` 이름이 한 열유속·대류 이름의 서로 다른 면을 가지면, 거부는 순서 없는 순회에서 먼저 만난 면을 가진 이름을 댔습니다. `thermal.transient3d`에서 구리 비아 카드에 `via.top`, 그다음 `z1`을 고정하고 `domain.z1`에 대류를 주면 `domain.z1 names faces that z1 holds at a fixed temperature; …`였습니다. 이제 문서의 첫 이름인 `via.top`을 대며, 코드와 경로는 같습니다. `joule.steady3d`는 이번 판부터 이 거부를 내며(전에는 그런 문서를 풀이가 `physics.<n>`에서 거부했습니다), 역시 문서 순서로 첫 고정 이름을 댑니다. `mechanics.thermoelastic3d`는 전에도 이 거부를 냈지만 가진 이름을 같은 순서 없는 방식으로 댔으며, 이제 역시 문서의 첫 이름을 댑니다. [과도 3D 열](packages/simcase/thermal_transient3d.md#키).
