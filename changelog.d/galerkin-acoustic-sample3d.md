# Added

## English

- `galerkin`: **`acoustics3d.solve_acoustic_sample_3d`, absorption of a finite sample on a 3D mesh.** The sample, of any shape and with several materials, cloths and plates, is set flush into a hard floor or lies on it with open edges. One factorization gives the absorption area for plane waves from many directions, and `hemisphere_directions` the weights of a diffuse field. `AcousticSampleWarning` names a mesh or an absorbing layer that is unfit for the wavelength or for a small sample.
- `physmat`: `equivalent_absorption_area` and `equivalent_scattering_area`.

## 한국어

- `galerkin`: **유한한 시편의 흡음을 3D 메시로 푸는 `acoustics3d.solve_acoustic_sample_3d`.** 모양이 자유롭고 여러 재료와 천, 판을 담은 시편을 단단한 바닥에 면을 맞추어 묻거나, 가장자리를 드러낸 채 바닥에 놓습니다. 한 번의 분해로 여러 방향의 평면파에 대한 흡음 면적을 구하고, `hemisphere_directions`가 확산 음장의 가중치를 줍니다. `AcousticSampleWarning`은 파장이나 작은 시편에 맞지 않는 메시와 흡수층을 알려 줍니다.
- `physmat`: `equivalent_absorption_area`와 `equivalent_scattering_area`를 더했습니다.
