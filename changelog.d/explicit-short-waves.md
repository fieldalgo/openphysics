# Added

## English

- `galerkin`, `simcase`: **explicit dynamics says when a wave is too short for the elements (`WavelengthWarning`, `W-WAVELENGTH-MESH`).** A pulse a few elements long lost up to half of its peak on the way through a bar, and more in a slower second material, without a word. The run now takes the middle frequency of every load and prescribed motion and reports a wave that falls behind by more than 0.05 rad on one way through the body, with how much shorter the elements should be. A load or motion along the face it acts on is judged by the slower shear speed, and a pulse on a steady load by itself. Results are unchanged. [Limits](docs/packages/galerkin/explicit_dynamics3d.md#limits).

## 한국어

- `galerkin`, `simcase`: **양함수 동역학이 요소에 비해 짧은 파를 알립니다(`WavelengthWarning`, `W-WAVELENGTH-MESH`).** 요소 몇 개 길이의 파형은 봉을 지나는 동안 봉우리를 절반까지 잃었고 더 느린 둘째 재료에서는 더 잃었는데 아무 말이 없었습니다. 이제 하중과 강제 운동마다 가운데 진동수를 구해, 물체를 한 번 지나는 동안 0.05 rad 넘게 늦어지는 파를 요소를 얼마나 줄이면 되는지와 함께 알립니다. 걸린 면에 나란한 하중이나 운동은 더 느린 전단 파속으로 판단하고, 고른 하중에 얹힌 파형은 따로 봅니다. 결과는 바뀌지 않습니다. [한계](packages/galerkin/explicit_dynamics3d.md#한계).
