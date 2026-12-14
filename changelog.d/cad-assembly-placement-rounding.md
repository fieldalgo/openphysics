# Fixed

## English

- `simcase`: **Studio no longer writes a half turn for a placement that is only a rounding tail away from no turn.** After a solve that turned a 37° instance back to its mates, the rotation's skew part held only rounding (1e-17), and the placement was written as 180° about an arbitrary axis, which the worker then refused. The angle now comes from both the skew part and the trace. A turn within 1e-9 rad of none is not written, a turn within 1e-9 rad of a half turn is written as 180°, and near a half turn the axis comes from R + Rᵀ. A constraint that already holds now leaves its instance where it is, in Studio and in the worker's diagnostics alike, so solving a solved assembly changes nothing. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **Studio가 회전 없음에서 반올림 꼬리만큼 떨어진 배치를 반 바퀴로 쓰지 않습니다.** 37° 돌린 인스턴스를 메이트에 맞춰 되돌린 풀이 뒤, 회전의 반대칭 부분에는 반올림(1e-17)만 남았고, 배치는 임의의 축에 대한 180°로 쓰여 작업기가 거부했습니다. 이제 각은 반대칭 부분과 대각합을 함께 써서 구합니다. 회전 없음에서 1e-9 rad 안의 회전은 쓰지 않고, 반 바퀴에서 1e-9 rad 안의 회전은 180°로 쓰며, 반 바퀴 가까이에서는 축을 R + Rᵀ에서 얻습니다. 이미 성립하는 구속은 Studio에서도 작업기의 진단에서도 인스턴스를 그 자리에 두므로, 푼 조립체를 다시 풀어도 아무것도 바뀌지 않습니다. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
