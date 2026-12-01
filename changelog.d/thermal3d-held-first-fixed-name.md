# Fixed

## English

- `simcase`: **`thermal.transient3d`, `joule.steady3d` and `mechanics.thermoelastic3d` name the first fixed name in document order when refusing a heat flux or convection on fixed faces.** When several `prescribed_temperature` names hold different faces of one heat flux or convection name, the refusal named whichever held a face met first in an unordered walk. With `via.top` and then `z1` fixed on the copper-via card and a convection on `domain.z1`, it read `domain.z1 names faces that z1 holds at a fixed temperature; …`. It now names `via.top`, the first in the document. Code and path are unchanged. [3D transient heat](docs/packages/simcase/thermal_transient3d.md#keys).

## 한국어

- `simcase`: **`thermal.transient3d`, `joule.steady3d`, `mechanics.thermoelastic3d`가 고정 면의 열유속·대류를 거부할 때 문서 순서로 첫 고정 이름을 댑니다.** 여러 `prescribed_temperature` 이름이 한 열유속·대류 이름의 서로 다른 면을 가지면, 거부는 순서 없는 순회에서 먼저 만난 면을 가진 이름을 댔습니다. 구리 비아 카드에서 `via.top`, 그다음 `z1`을 고정하고 `domain.z1`에 대류를 주면 `domain.z1 names faces that z1 holds at a fixed temperature; …`였습니다. 이제 문서의 첫 이름인 `via.top`을 댑니다. 코드와 경로는 같습니다. [과도 3D 열](packages/simcase/thermal_transient3d.md#키).
