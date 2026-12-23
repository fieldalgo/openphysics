# Fixed

## English

- `simcase` Studio: **a missing CAD worker, or one of another release, says what to do.** `CAD_WORKER` now carries `params` `{"reason": "missing"}` and a message that names the `openphysics-cad-worker` wheel and `OPENPHYSICS_CAD_WORKER`. A worker of another release is `CAD_VERSION` with `params` `{"reason": "worker", "protocol", "kernel", "expected_protocol", "expected_kernel"}`, and one that lacks a feature has `{"reason": "worker_feature", "feature"}`. Studio words each in English and Korean; before, it said that the document's version was not supported. [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- `simcase` Studio: **CAD 작업기가 없거나 다른 릴리스일 때 할 일을 알립니다.** `CAD_WORKER`는 이제 `params` `{"reason": "missing"}`과 `openphysics-cad-worker` 휠과 `OPENPHYSICS_CAD_WORKER`를 이름하는 문구를 가집니다. 다른 릴리스의 작업기는 `params` `{"reason": "worker", "protocol", "kernel", "expected_protocol", "expected_kernel"}`의 `CAD_VERSION`이고, 기능이 빠진 작업기는 `{"reason": "worker_feature", "feature"}`입니다. Studio는 각각을 영어와 한국어로 알립니다. 전에는 문서 버전을 지원하지 않는다고 말했습니다. [작업 공간](packages/simcase/workspace.md).
