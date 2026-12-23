# Fixed

## English

- `simcase` Studio: **a CAD solve child that ends with an exception says why.** The run used to answer only "The study worker did not finish (CalledProcessError)." It now gives the last exception line of the child's error output, with file paths cut to their last part so no directory or user name is shown: `CAD_HEAT` "The study worker did not finish: …", `params` `{reason: "worker_failed", error}`. When the error is a name or module that the installed galerkin lacks, as an installed galerkin older than simcase gives, `params.galerkin` `{installed, required}` is added and the words say that galerkin does not match this simcase (or is an older build of the same version) and to reinstall them together. The synchronous run and the job route answer alike. simcase already requires the exact galerkin version (`galerkin==0.0.2`); a development install of the same number can still be older.

## 한국어

- `simcase` Studio: **예외로 끝난 CAD 풀이 자식이 까닭을 말합니다.** 이전에는 "The study worker did not finish (CalledProcessError)."라고만 답했습니다. 이제 자식의 오류 출력에서 마지막 예외 줄을 주며, 파일 경로는 마지막 부분만 남겨 디렉터리나 사용자 이름이 보이지 않습니다: `CAD_HEAT` "The study worker did not finish: …", `params` `{reason: "worker_failed", error}`. 오류가 설치된 galerkin에 없는 이름이나 모듈이면(simcase보다 오래된 galerkin이 설치된 경우) `params.galerkin` `{installed, required}`가 붙고, 문장이 galerkin이 이 simcase와 맞지 않는다는 것(또는 같은 번호의 더 오래된 빌드라는 것)과 둘을 함께 다시 설치하라는 것을 말합니다. 동기 실행과 작업 경로가 똑같이 답합니다. simcase는 이미 정확한 galerkin 버전(`galerkin==0.0.2`)을 요구하지만, 같은 번호의 개발 설치는 여전히 더 오래될 수 있습니다.
