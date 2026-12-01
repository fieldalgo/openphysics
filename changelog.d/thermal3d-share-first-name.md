# Fixed

## English

- `simcase`: **`thermal.transient3d`, `joule.steady3d` and `mechanics.thermoelastic3d` name the first earlier name when refusing two heat flux or convection names on one face.** When a name shared faces with several names read before it, the refusal named whichever shared a face met first in an unordered walk. On card 1, a heat flux on `stack.oxide.domain.x0` and then on `stack.sub.domain.x0`, and a convection on `domain.x0`, read `stack.sub.domain.x0 and domain.x0 share faces; …`. It now names `stack.oxide.domain.x0`, the first read: heat-flux names in document order, then convection names. Code and path are unchanged. [3D transient heat](docs/packages/simcase/thermal_transient3d.md#keys).

## 한국어

- `simcase`: **`thermal.transient3d`, `joule.steady3d`, `mechanics.thermoelastic3d`가 한 면의 두 열유속·대류 이름을 거부할 때 먼저 읽은 첫 이름을 댑니다.** 한 이름이 그보다 먼저 읽은 여러 이름과 면을 공유하면, 거부는 순서 없는 순회에서 먼저 만난 면을 공유하는 이름을 댔습니다. 카드 1에서 `stack.oxide.domain.x0`, 그다음 `stack.sub.domain.x0`에 열유속을 주고 `domain.x0`에 대류를 주면 `stack.sub.domain.x0 and domain.x0 share faces; …`였습니다. 이제 먼저 읽은 `stack.oxide.domain.x0`을 댑니다. 읽는 순서는 문서 순서의 열유속 이름, 그다음 대류 이름입니다. 코드와 경로는 같습니다. [과도 3D 열](packages/simcase/thermal_transient3d.md#키).
