# Fixed

## English

- simcase: **Bodies in contact with no support among them are refused with a reason.** Two bodies held only through each other, none of them supported (as when a study leaves out the floor that carried the support), ended the run with "KeyError: 'values'"; they are now refused before meshing with `CAD_STRUCTURE_ANCHOR` `none`, as a separated or bonded layout is. A contact refusal in a study that lists its bodies is now returned as such. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **지지가 하나도 없는 접촉 바디를 까닭과 함께 거절합니다.** 서로를 통해서만 잡히고 어느 것도 지지되지 않은 두 바디(스터디가 지지를 지닌 바닥을 뺄 때처럼)는 "KeyError: 'values'"로 실행을 끝냈는데, 이제 분리나 붙음의 배치처럼 메시 전에 `CAD_STRUCTURE_ANCHOR` `none`으로 거절됩니다. 바디를 지정하는 스터디의 접촉 거절도 이제 그대로 돌려줍니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
