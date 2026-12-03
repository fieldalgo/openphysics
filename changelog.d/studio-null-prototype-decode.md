# Fixed

## English

- `simcase` Studio: **a session file cannot set the prototype of an object the workspace builds from it.** The compact map decoder copied a multiphysics run's result, its physics, a coupled block and its refractive_index with `out[key] = value`, so a `"__proto__"` key in a file whose run records were re-digested became the copied object's prototype (eight positions of a version 17 file), and a `"__proto__"` entry under a run's `result.physics` passed the check that refuses any other extra entry. Every reader that copies a file's keys now copies them into an object without a prototype: the key stays an ordinary own key, is checked like any other and is written back when the file is saved again. No key is refused for its name. [Security](docs/security.md).

## 한국어

- `simcase` Studio: **세션 파일이 workspace가 만드는 객체의 프로토타입을 정할 수 없습니다.** 압축 맵 해독기는 다중물리 실행의 결과, 그 물리, coupled 블록과 refractive_index를 `out[key] = value`로 옮겼으므로, 실행 기록을 다시 요약한 파일의 `"__proto__"` 키가 옮긴 객체의 프로토타입이 되었고(버전 17 파일의 여덟 위치), 실행의 `result.physics` 아래 `"__proto__"` 항목은 다른 여분 항목을 거부하는 확인을 통과했습니다. 이제 파일의 키를 옮기는 모든 읽기는 프로토타입이 없는 객체로 옮깁니다. 키는 보통의 자기 키로 남아 다른 키처럼 확인되고, 파일을 다시 저장할 때 그대로 쓰입니다. 이름 때문에 거부하는 키는 없습니다. [보안](security.md).
