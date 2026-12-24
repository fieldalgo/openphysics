# Changed

## English

- `physmat`: **answers change: three handbook values without a source are replaced by the sourced records.** A document or script that names `physmat:Si` for mechanics, or reads the electrical conductivity of `Al`, gives other numbers than before.
  - `Si` Young's modulus: 170 GPa → 162.72 GPa (−4.3 %), and Poisson ratio: 0.28 → 0.2228, the values of `silicon`. The old pair was not one material: 170 GPa holds along <110> and 0.28 along <100>, which together made the bulk modulus 32 % too large.
  - `Al` electrical conductivity: 3.5e7 S/m → 3.774e7 S/m (+7.8 %), the value of `aluminum_electrical` at 293 K.
  - What it does, in the shipped examples with `Si` in place of their material: the natural frequencies of `frame_beam_modes` fall by 2.2 %, the deflection of `frame_portal_lateral_load` grows by 4.4 %, and the tip of `fsi_flap_steady` moves 7.8 % further. The Joule heat of an aluminium conductor at a given voltage grows by 7.8 %, and at a given current falls by 7.3 %. No shipped example reads these values. To keep the old answer, write the old number in a local record.

## 한국어

- `physmat`: **답이 바뀝니다: 출처가 없던 핸드북 값 셋을 출처가 있는 레코드의 값으로 바꿉니다.** 역학에서 `physmat:Si`를 쓰거나 `Al`의 전기전도율을 읽는 문서와 스크립트는 전과 다른 수를 냅니다.
  - `Si`의 영률은 170 GPa → 162.72 GPa(−4.3 %), 푸아송 비는 0.28 → 0.2228로, `silicon`의 값입니다. 옛 값은 한 재료의 짝이 아니었습니다. 170 GPa는 <110>, 0.28은 <100> 방향의 값이라 체적 탄성 계수가 32 % 컸습니다.
  - `Al`의 전기전도율은 3.5e7 S/m → 3.774e7 S/m(+7.8 %)로, `aluminum_electrical`의 293 K 값입니다.
  - 배포 예제의 재료를 `Si`로 바꿔 보면 `frame_beam_modes`의 고유 진동수가 2.2 % 낮아지고, `frame_portal_lateral_load`의 처짐이 4.4 % 커지며, `fsi_flap_steady`의 끝이 7.8 % 더 움직입니다. 알루미늄 도체의 줄 발열은 전압이 정해져 있으면 7.8 % 커지고, 전류가 정해져 있으면 7.3 % 줄어듭니다. 이 값을 읽는 배포 예제는 없습니다. 옛 답이 필요하면 옛 수를 로컬 레코드에 적으십시오.
