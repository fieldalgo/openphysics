# Changed

## English

- `galerkin`, `simcase`: **contact between two elastic bodies counts the elements of both surfaces.** `W-CONTACT-COARSE` and `W-CONTACT-PRESSURE` looked at the slave surface only. A fine slave surface on a coarse master was told "0 to 70 % too high" with a largest pressure 5.2 times Hertz's and a force 10 % off. The coarser surface counts now, also in `elements_to_edge`, and the messages say how far the pressure can be off when the two meshes differ. Results are unchanged. [Elements across the contact](docs/packages/simcase/mechanics_contact3d.md#elements-across-the-contact).

## 한국어

- `galerkin`, `simcase`: **두 탄성체의 접촉에서 두 표면의 요소를 모두 셉니다.** `W-CONTACT-COARSE`와 `W-CONTACT-PRESSURE`는 종속면만 보았습니다. 성긴 주면에 고운 종속면을 대면 최대 압력이 헤르츠의 5.2배이고 힘이 10 % 틀린데도 «0~70 % 큼»이라고 했습니다. 이제 성긴 쪽을 세고 `elements_to_edge`도 같으며, 두 메시가 다를 때 압력이 얼마나 틀릴 수 있는지 알립니다. 결과는 바뀌지 않습니다. [접촉 영역의 요소 수](packages/simcase/mechanics_contact3d.md#접촉-영역의-요소-수).
