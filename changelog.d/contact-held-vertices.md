# Fixed

## English

- simcase: **A contact whose two sides are held together at the same place settles.** A contact vertex held on both sides to the same displacement is left out of the contact and its force goes to the supports' reactions, so a tube pressed into a ring from inside and held with it at the same end is solved at order 1 instead of refused with `contact_settle`; its weighted gap is not checked. A `contact_settle` refusal now gives in `iterations` the number of sets the solve tried, not null. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **두 쪽이 같은 자리에서 함께 잡힌 접촉이 풀립니다.** 두 쪽이 같은 변위로 잡힌 접촉 꼭짓점은 접촉에서 빠지고 그 힘은 지지의 반력이 가져가므로, 안에서 고리로 눌리며 같은 끝에서 함께 잡힌 관이 `contact_settle`로 거절되지 않고 1차에서 풀립니다. 그 꼭짓점의 가중 틈은 검사하지 않습니다. `contact_settle` 거절은 이제 `iterations`에 null 대신 풀이가 해 본 집합의 수를 줍니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
