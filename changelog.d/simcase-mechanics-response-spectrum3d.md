# Added

## English

- `simcase`: **`mechanics.response_spectrum3d` documents.** The peak displacement, stress, support reaction and base shear of one supported `3d` component shaken at its supports, from a design response spectrum (Sa or Sd over frequency or period), the lowest modes combined by SRSS or CQC with an optional missing-mass correction, run without Python by `simcase run`. The arrays equal `galerkin.response_spectrum3d` bit for bit. Modes that carry less than 90 % of the mass, with no correction, are reported as `W-MODES-INCOMPLETE`. Example `response_spectrum_cantilever`. [Response spectrum documents](docs/packages/simcase/mechanics_response_spectrum3d.md).

## 한국어

- `simcase`: **`mechanics.response_spectrum3d` 문서.** 지지가 흔들리는 `3d` 구성 요소 하나의 최대 변위, 응력, 지지 반력, 밑면 전단력을 설계 응답 스펙트럼(주파수나 주기에 대한 Sa 또는 Sd)에서 구합니다. 가장 낮은 모드들을 SRSS나 CQC로 합치고 누락 질량 보정을 더할 수 있으며, `simcase run`으로 Python 없이 돌립니다. 배열은 `galerkin.response_spectrum3d`와 비트까지 같습니다. 보정 없이 모드들이 질량의 90 %보다 적게 나르면 `W-MODES-INCOMPLETE`로 알립니다. 예제는 `response_spectrum_cantilever`입니다. [응답 스펙트럼 문서](packages/simcase/mechanics_response_spectrum3d.md).
