# Changed

## English

- Studio CAD: **a mesh stopped at the time limit no longer loses the shape it had worked out.** The model is kept as soon as it is made, before the faces are sampled, so asking again starts from it; until now it was lost where the server had to stop the worker. The refusal then says that the shape is kept (`during` `sampling`, `model_kept`). The time limit is unchanged. [Version 16 section 10](docs/packages/simcase/cad_document_v16.md).

## 한국어

- Studio CAD: **시간 제한에 걸려 멈춘 메시가 이미 만든 형상을 더는 잃지 않습니다.** 모델을 만들자마자, 면을 샘플링하기 전에 간직하므로 다시 물으면 거기서 시작합니다. 지금까지는 서버가 작업기를 멈추면 모델이 사라졌습니다. 이때 거부 응답은 형상이 보관되었다고 알립니다(`during` `sampling`, `model_kept`). 시간 제한은 그대로입니다. [버전 16 10절](packages/simcase/cad_document_v16.md).
