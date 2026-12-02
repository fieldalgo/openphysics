# Fixed

## English

- `simcase`: **A Python integer is read as its JSON text is, at most 1000 characters.** `Document.from_dict` and `reader.read` took an integer of any size; one of more than 4,300 digits (`10**4300`) then raised a bare `ValueError` when the document's canonical text was written, wherever it stood. An integer whose JSON text would be longer than 1000 characters is now `E-DOMAIN` at its path, in the JSON reader's words ("a number of 1001 characters is longer than the 1000 this reader takes"). `reader.read` itself no longer returns such an integer; inside a document an integer of 1,001 to 4,300 digits was already refused by whatever read it, and is now refused by the reader first.

## 한국어

- `simcase`: **Python 정수는 그 JSON 텍스트와 같이 최대 1000자까지 읽습니다.** `Document.from_dict`와 `reader.read`는 크기에 상관없이 정수를 받았고, 4,300자리를 넘는 정수(`10**4300`)는 문서의 정규 텍스트를 쓸 때 어느 자리에 있든 `ValueError`가 그대로 나왔습니다. 이제 JSON 텍스트가 1000자를 넘게 되는 정수는 JSON 리더의 문구("a number of 1001 characters is longer than the 1000 this reader takes")로 그 경로에서 `E-DOMAIN`입니다. `reader.read` 자체도 그런 정수를 더는 돌려주지 않습니다. 문서 안에서 1,001~4,300자리 정수는 그것을 읽는 쪽에서 이미 거부되던 값이며, 이제는 리더가 먼저 거부합니다.
