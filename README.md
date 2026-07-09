# nocc

NOcc (net occurrences) を調べるための Python スクリプト集です。

NOcc は repeat `x` の出現のうち、別のより長い repeat の出現区間に覆われないものを `NOcc(x)` とし、`NF(x) = |NOcc(x)|` として数えます。空文字も扱い、空文字の `NOcc` / `NF` は別列で表示します。

外部ライブラリは不要です。Python 3.10 以降で動きます。

## Files

| file | target string |
| --- | --- |
| `outputs/nocc_fibonacci.py` | Fibonacci 文字列 |
| `outputs/nocc_thuemorse.py` | Thue-Morse 文字列 |
| `outputs/nocc_debruijn.py` | de Bruijn 列 |

## Fibonacci

`n` を入力すると、1 番目から `n` 番目までの Fibonacci 文字列について表を出力します。

```powershell
python outputs\nocc_fibonacci.py 6
```

定義:

```text
F1 = a
F2 = ab
Fn = F(n-1) + F(n-2)
```

NOcc の出現文字列と位置も表示する場合:

```powershell
python outputs\nocc_fibonacci.py 6 --show-strings
```

`n` 番目だけ詳細表示する場合:

```powershell
python outputs\nocc_fibonacci.py 6 --single --positive-nf --limit 0
```

## Thue-Morse

`n` を入力すると、1 番目から `n` 番目までの Thue-Morse 文字列について表を出力します。

```powershell
python outputs\nocc_thuemorse.py 5
```

定義:

```text
T1 = a
T(n+1) = mu(Tn)
mu(a) = ab
mu(b) = ba
```

NOcc の出現文字列と位置も表示する場合:

```powershell
python outputs\nocc_thuemorse.py 5 --show-strings
```

`n` 番目だけ詳細表示する場合:

```powershell
python outputs\nocc_thuemorse.py 5 --single --positive-nf --limit 0
```

## de Bruijn

`outputs/nocc_debruijn.py` は Python スクリプトなので、コンパイルは不要です。alphabet size `k` と order `m` を指定して実行します。

```powershell
python outputs\nocc_debruijn.py 2 3
```

この例では de Bruijn 列 `B(2, 3)` を列挙し、BWT、BWT の連数、NOcc を表形式で出力します。標準出力では、各モードごとに BWT の連数が最小・最大になる代表行を 1 行ずつ表示し、同じ run 数を持つ行数を `case count` に表示します。

明示的なアルファベットを使う場合:

```powershell
python outputs\nocc_debruijn.py 2 3 --alphabet 01
```

表にも全列挙行を表示する場合:

```powershell
python outputs\nocc_debruijn.py 2 3 --all
```

最小・最大の run 数を達成する行をすべて表示する場合:

```powershell
python outputs\nocc_debruijn.py 2 3 --extreme-all
```

代表元だけに絞る場合:

```powershell
python outputs\nocc_debruijn.py 2 3 --canonical-only
```

モード:

| mode | text used for computation |
| --- | --- |
| `circular` | de Bruijn 列を環状文字列として扱う。終端記号 `$` は付けない |
| `linear` | `sequence + sequence[:m-1] + "$"` を線形文字列として扱う |

片方のモードだけ表示する場合:

```powershell
python outputs\nocc_debruijn.py 2 3 --mode circular
python outputs\nocc_debruijn.py 2 3 --mode linear
```

`NOcc positions` 列には、NOcc になる出現開始位置だけを表示します。空文字の NOcc 位置も含めたい場合:

```powershell
python outputs\nocc_debruijn.py 2 3 --include-empty
```

## CSV / JSON

各スクリプトは CSV と JSON 出力に対応しています。

```powershell
python outputs\nocc_fibonacci.py 6 --csv outputs\fibonacci.csv
python outputs\nocc_thuemorse.py 5 --json
python outputs\nocc_debruijn.py 2 3 --csv outputs\debruijn.csv
```

## Common Output Columns

| column | meaning |
| --- | --- |
| `BWT+$ runs` / `BWT runs` | 終端記号あり / なしの BWT の連数 |
| `run case` | de Bruijn 表で、その行が BWT 連数の `min` / `max` のどちらに該当するか |
| `case count` | de Bruijn 表の標準出力で、同じ `run case` に該当する行数 |
| `runs` | de Bruijn 表での BWT の連数 |
| `repeats` | 空文字を含めた repeat 数 |
| `NOcc total incl empty` | NOcc 合計。空文字を含む |
| `NOcc total excl empty` | NOcc 合計。空文字を除く |
| `empty NF` | 空文字の net frequency |
| `empty NOcc` | 空文字の NOcc 位置 |
| `NOcc positions` | de Bruijn 表での NOcc になる出現開始位置 |
