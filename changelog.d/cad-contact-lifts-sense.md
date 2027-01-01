# Fixed

## English

- simcase: **A contact refusal for a load that lifts bodies off says which way they go.** The `contact_lifts` refusal's motion is now written with its sense and the ratios between the groups that move (`other` for each group, one factor for all), since `translation` and `rotation` name an axis without a sense: a block pulled off along −x no longer reads as a translation along x. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **바디를 들어 올리는 하중의 접촉 거절이 어느 쪽으로 가는지 말합니다.** `contact_lifts` 거절의 운동을 이제 방향과 움직이는 묶음 사이의 비율과 함께 적습니다(묶음마다 `other`, 모두 한 인수로). `translation`과 `rotation`은 방향 없는 축만 적기 때문이며, −x로 당겨지는 블록이 더는 x 방향 옮김으로 읽히지 않습니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
