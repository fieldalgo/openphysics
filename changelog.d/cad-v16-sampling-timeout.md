# Changed

## English

- simcase: **CAD document version 16 names the refusal of a sampling with no time left**: a replay for meshing whose sampling needs another round when too little of the request's time is left is refused `CAD_WORKER` `timeout` with `during` `sampling`, instead of answering with an earlier sampling, so that the same request never gives two meshes on two machines.

## 한국어

- simcase: **CAD 문서 버전 16이 시간이 남지 않은 표본의 거부에 이름을 붙입니다**: 메시를 위한 재생에서 표본이 한 번 더 돌아야 하는데 요청의 남은 시간이 모자라면, 앞의 표본으로 답하지 않고 `during` `sampling`을 가진 `CAD_WORKER` `timeout`으로 거부하므로, 같은 요청이 두 기계에서 두 메시를 주지 않습니다.
