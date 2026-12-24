# Fixed

## English

- `galerkin`: 3D electrostatics: **a separate part of the mesh whose potential is far smaller than another part's is no longer accepted wrong.** The residual was compared with the largest flux of the whole mesh. A body of permittivity ratio 1e12 to 9e13 at 1e-10 V, meshed together with a capacitor at 1 V, came back up to 1.5 % wrong without a message. The residual is now compared with the flux of the same part, and such a body is refused, as it is alone. The direct results that are returned are unchanged, bit for bit. [Limits](docs/packages/galerkin/electrostatics_3d.md#limits).

## 한국어

- `galerkin`: 3D 정전 해석: **메시의 떨어진 부품 하나가 다른 부품보다 훨씬 작은 전위를 가질 때 틀린 답을 받아들이지 않습니다.** 잔차를 메시 전체의 가장 큰 흐름과 견주고 있었습니다. 1 V 축전기와 함께 메시로 만든 1e-10 V, 유전율 비 1e12~9e13의 물체가 아무 말 없이 최대 1.5 % 틀린 답을 냈습니다. 이제 같은 부품의 흐름과 견주며, 그런 물체는 따로 풀 때처럼 거부합니다. 직접 풀이가 돌려주는 답은 비트까지 그대로입니다. [한계](packages/galerkin/electrostatics_3d.md#한계).
