# Added

## English

- `galerkin`: **a warning when a closed 3D enclosure loses heat to its ambient temperature.** Where one surface hides part of another, the view-factor row sums miss 1 and `solve_steady_heat_3d(enclosure_radiation=...)` sends the difference to `ambient_temperature`. A black cube of side 0.5 in a unit cube, 1000 K and 990 K with a 300 K ambient, had the net heat into the outer wall off by −84 %, −14 % and +5 % with 1, 2 and 3 squares a side, silently. `EnclosureBalanceWarning` now says so when a group of faces encloses a cavity, or is closed to within 2 % of its view, and this heat exceeds 3 % of what the faces, or those of one tag, exchange with each other. Faces that do not enclose the cavity may have a real opening that small, so the message then asks. Results are unchanged. A `thermal.steady3d` document gets the diagnostic `W-ENCLOSURE-BALANCE`. [Balance of a closed enclosure](docs/packages/galerkin/enclosure_radiation_3d.md#balance-of-a-closed-enclosure).

## 한국어

- `galerkin`: **닫힌 3D 함체가 주변 온도로 열을 잃을 때의 경고.** 한 면이 다른 면의 일부를 가리면 시야 인자의 행 합이 1에서 벗어나고, `solve_steady_heat_3d(enclosure_radiation=...)`는 그 차이를 `ambient_temperature`로 보냅니다. 단위 정육면체 안의 한 변 0.5인 검은 정육면체(1000 K와 990 K, 주변 300 K)에서 바깥 벽으로 들어가는 알짜 열이 한 변의 정사각형 1, 2, 3개에서 −84 %, −14 %, +5 % 틀렸지만 아무 알림이 없었습니다. 이제 면 무리가 공동을 완전히 둘러싸거나 시야의 2 % 안에서 닫혀 있고, 이 열이 면끼리 또는 한 태그의 면이 교환하는 열의 3 %를 넘으면 `EnclosureBalanceWarning`이 알립니다. 완전히 둘러싸지 않은 면에는 그만큼 작은 틈이 실제로 있을 수 있으므로 그때 메시지는 질문으로 적습니다. 결과 값은 바뀌지 않습니다. `thermal.steady3d` 문서에는 진단 `W-ENCLOSURE-BALANCE`가 붙습니다. [닫힌 함체의 열수지](packages/galerkin/enclosure_radiation_3d.md#닫힌-함체의-열수지).
