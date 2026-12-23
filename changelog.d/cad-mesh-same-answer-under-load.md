# Fixed

## English

- CAD meshing: **a request now gets the same mesh boundary however busy the machine is, or a named time refusal.** Whether the worker samples a model again (a sphere face seeded again, or cone and sphere faces laid again for their smallest angle) used to depend also on the time left: without twice the longest sampling's time, it answered with the sampling before. A busy machine could then give a different boundary, or a refusal, where a quiet one meshed (the public NIST FTC-07 rd at h 20.32 gave two boundaries by the time taken; CTC-04 rd was refused when busy). The samplings made now follow from their answers alone. When one they call for has not the time left, the request is refused as `CAD_WORKER` with reason `timeout` and `during` `sampling`. A refusal is never kept for reuse, so the same request meshes when asked again on a quieter machine.

## 한국어

- CAD 메시: **이제 요청은 기계가 얼마나 바쁘든 같은 메시 경계를 받거나, 이름 있는 시간 거부를 받습니다.** 작업기가 모델을 다시 표본할지(구 면을 다시 씨앗하거나, 원뿔·구 면을 가장 작은 각 때문에 다시 놓는 것)는 남은 시간에도 달려 있었습니다: 가장 긴 표본 시간의 두 배가 남지 않으면 그 전 표본으로 답했습니다. 그래서 바쁜 기계는 한가한 기계가 메시한 곳에서 다른 경계나 거부를 줄 수 있었습니다(공개 NIST FTC-07 rd, h 20.32는 걸린 시간에 따라 경계가 둘; CTC-04 rd는 바쁠 때 거부). 이제 어떤 표본을 할지는 표본의 답만으로 정합니다. 그 규칙이 부르는 표본에 남은 시간이 모자라면 요청을 `CAD_WORKER`, 이유 `timeout`, `during` `sampling`으로 거부합니다. 거부는 다시 쓰려고 보관하지 않으므로, 같은 요청을 덜 바쁜 기계에서 다시 하면 메시됩니다.
