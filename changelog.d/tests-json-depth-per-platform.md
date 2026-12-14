# Changed

## English

- `simcase`: **the document-format page says that the depth at which a text without the format key is refused depends on the platform's Python, and the test follows it.** Such a text is parsed with `json.loads`; CPython 3.12 on Linux reads 5,000 levels, while on Windows Server 2022 a text that deep was refused as "the JSON nesting is too deep" (`E-JSON`), so `test_a_plain_json_text_the_parser_reads_keeps_its_format_refusal` failed there. The test now halves 5,000 until `json.loads` reads the text (failing below 100) and asserts the same format refusal at that depth; on Linux it still uses 5,000. The reader is unchanged. [Document format](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **형식 키가 없는 텍스트가 거부되는 깊이는 플랫폼의 Python에 따라 다르다고 문서 형식 페이지에 적고, 테스트도 그에 맞춥니다.** 그런 텍스트는 `json.loads`로 읽습니다. Linux의 CPython 3.12는 5,000단계를 읽지만 Windows Server 2022에서는 그 깊이의 텍스트가 "the JSON nesting is too deep"(`E-JSON`)으로 거부되어 `test_a_plain_json_text_the_parser_reads_keeps_its_format_refusal`이 실패했습니다. 이제 테스트는 `json.loads`가 읽을 때까지 5,000을 반으로 줄이고(100 아래면 실패) 그 깊이에서 같은 형식 거부를 단언합니다. Linux에서는 여전히 5,000을 씁니다. 읽기 코드는 그대로입니다. [문서 형식](packages/simcase/document_format.md).
