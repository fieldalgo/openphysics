# Fixed

## English

- Studio CAD: **a model with imported parts is no longer stopped at every try to mesh it when the parts have to be checked again**, as after an update or on another computer. Studio now checks the imported parts in a step of their own, with its own time limit, and then prepares the mesh. Before, both shared one limit, and a stopped try kept nothing for the next. The first mesh of such a model can take up to twice as long before it answers; later ones are as quick as before. [Docs](docs/packages/simcase/cad_document_v7.md#4-the-import-feature-and-the-step-coverage).

## 한국어

- Studio CAD: **가져온 부품을 다시 검사해야 할 때 메시를 만들 때마다 멈추던 문제를 고쳤습니다.** 갱신한 뒤나 다른 컴퓨터에서 그랬습니다. 이제 Studio는 가져온 부품을 따로 한 단계에서 그 단계만의 시간 한도로 검사한 다음 메시를 준비합니다. 전에는 둘이 한 한도를 나눠 썼고, 멈춘 시도는 다음 시도를 위해 아무것도 남기지 않았습니다. 이런 모델의 첫 메시는 답이 오기까지 최대 두 배 걸릴 수 있고, 그다음부터는 전처럼 빠릅니다. [문서](packages/simcase/cad_document_v7.md#4-가져오기-피처와-step-지원-범위).
