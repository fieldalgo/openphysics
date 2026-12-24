# Fixed

## English

- Studio: **a project saved while it is still opening holds all its models.** The first time a project with a multiphysics model was opened in a tab, Studio asked the server for the list of model types after it had already replaced the optical model. A save in that moment, or on a slow server, wrote a file without the multiphysics model and did not say so. The list is now read before anything in the tab changes.

## 한국어

- Studio: **여는 중에 저장한 프로젝트에도 모든 모델이 들어갑니다.** 탭에서 다중물리 모델이 있는 프로젝트를 처음 열 때, Studio는 광학 모델을 이미 바꾼 뒤에 모델 종류 목록을 서버에 물었습니다. 그 사이에 저장하면(서버가 느리면 더 쉽게) 다중물리 모델이 빠진 파일이 아무 말 없이 쓰였습니다. 이제 탭의 내용을 바꾸기 전에 목록을 읽습니다.
