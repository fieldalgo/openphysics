# Added

## English

- `simcase`: **a waveguide mode run says when its mesh makes the loss wrong.** The propagation loss of an absorbing or open guide and the bend loss are the small imaginary part of n_eff, and a mesh that is good enough for n_eff could miss them by 5 to 30 % without a word. `em.modes2d` now estimates that error and warns with `W-WAVELENGTH-MESH` above 4 %, with its size and an element size to try. Results are unchanged. [Losses and the mesh](docs/packages/simcase/pml_modes.md#is-the-mesh-fine-enough-for-the-loss).

## 한국어

- `simcase`: **도파관 모드 실행이 메시 탓에 손실이 틀리면 알립니다.** 흡수하거나 열린 도파관의 전파 손실과 굽힘 손실은 n_eff의 작은 허수부여서, n_eff에는 충분한 메시에서도 아무 말 없이 5–30 % 틀릴 수 있었습니다. 이제 `em.modes2d`가 그 오차를 추정해 4 %를 넘으면 오차의 크기와 시도할 요소 크기를 담아 `W-WAVELENGTH-MESH`로 경고합니다. 결과는 바뀌지 않습니다. [손실과 메시](packages/simcase/pml_modes.md#손실에-메시가-충분히-고운가).
