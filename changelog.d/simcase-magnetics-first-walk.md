# Added

## English

- `simcase`: **Iron past saturation is told in every kind that solves the magnetic field of currents or magnets.** A solenoid valve at six times its current had iron at 5.2 T; `em.magnetostatics2d` said so, but `em.transient_eddy2d`, and with it Studio's 2D magnetics page, did not. `W-SATURATION`, with the same limits, now also comes from `em.transient_eddy2d`, `em.eddy_current2d`, `em.eddy_current3d`, both induction heating kinds and the rotating machines. No result changes. [The limit and what it was judged on](docs/packages/simcase/em_magnetostatics2d.md#iron-past-saturation).
- `simcase`: **A magnetics document names the materials that give no `relative_permeability`.** They are solved as nonmagnetic, which is right for copper and air; iron left without it gave a flux 12 times too small, and the screen did not say so.
- `simcase`: messages that now say what to write: `turns` in `em.magnetostatics2d` (give ampere-turns), a list where a tagged array goes, a material name that the library does not have, a mesh over the mesher's limit (`E-MESH-COUNT` at `mesh.element_size`), a model document opened as a 2D magnetics session. Studio labels the field of an axisymmetric run B_r and B_z.
- `galerkin`: `magnetic_force` takes a `thickness` equal to the clearance around the part; rounding refused it. The page of `em.magnetostatics2d` shows how to [get the force on a part](docs/packages/simcase/em_magnetostatics2d.md#the-force-on-a-part).

## 한국어

- `simcase`: **전류나 자석의 자기장을 푸는 모든 종류가 포화를 넘은 철을 알립니다.** 솔레노이드 밸브에 전류를 여섯 배로 주면 철이 5.2 T가 됩니다. `em.magnetostatics2d`는 알렸지만 `em.transient_eddy2d`와, 그것으로 푸는 Studio의 2D 자기 페이지는 말이 없었습니다. 이제 같은 한계의 `W-SATURATION`이 `em.transient_eddy2d`, `em.eddy_current2d`, `em.eddy_current3d`, 유도 가열 두 종류, 회전기에서도 나옵니다. 결과는 바뀌지 않습니다. [한계와 판정 근거](packages/simcase/em_magnetostatics2d.md#포화를-넘은-철).
- `simcase`: **자기 문서가 `relative_permeability`를 주지 않은 재료의 이름을 알립니다.** 그런 재료는 비자성으로 풉니다. 구리와 공기에는 맞지만, 철에서 빠뜨리면 자속이 12배 작게 나왔고 화면에는 아무 말이 없었습니다.
- `simcase`: 무엇을 써야 하는지 말하게 된 메시지: `em.magnetostatics2d`의 `turns`(암페어 턴으로 줌), 꼬리표 배열 자리에 쓴 목록, 라이브러리에 없는 재료 이름, 메셔의 한도를 넘은 메시(`mesh.element_size`의 `E-MESH-COUNT`), 2D 자기 세션으로 연 모델 문서. Studio는 축대칭 실행의 자기장을 B_r, B_z로 적습니다.
- `galerkin`: `magnetic_force`가 부품 둘레의 틈과 같은 `thickness`를 받습니다. 전에는 반올림 때문에 거부했습니다. `em.magnetostatics2d` 문서에 [부품에 걸리는 힘을 얻는 방법](packages/simcase/em_magnetostatics2d.md#부품에-걸리는-힘)을 적었습니다.
