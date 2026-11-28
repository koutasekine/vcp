# Matrix / Policy Guide

この文書では、VCP Library の密行列クラス `vcp::matrix` と policy の関係を
説明します。疎行列 `vcp::spmatrix` については [spmatrix.md](spmatrix.md) を参照して
ください。

## 概要

### この文書で分かること

- `vcp::matrix` の公開されている関数のすべての呼び出し方と、戻り値の型、失敗の
  ときの振る舞い(例外を投げるか)
- policy(`mats2`・`mats`・`minimats`・`pdblas`・`pddblas`・`imats`・`pidblas`)ごとに、
  同じ呼び出し方が何を計算するか

基本形は次の通りです。

```cpp
vcp::matrix<ElementType, Policy>
```

`ElementType` は行列要素の型です。`double`、`kv::dd`、`kv::mpfr<N>`、
`kv::interval<double>` などを指定します。`Policy` は、行列積、線形方程式、逆行列、
固有値計算などをどの実装で行うかを指定します。`Policy` を省略すると
`vcp::mats2<ElementType>` が使われます。

### 最小の例

密行列を組み立て、連立一次方程式を解き、固有値を求めるプログラムです。

```cpp
#include <iostream>

#include <vcp/mats2.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>

int main() {
    vcp::matrix<double> A, b, x, E, V;

    // 3 x 3 の対称行列を組み立てる
    A.zeros(3, 3);
    A(0, 0) = 4; A(0, 1) = 1;
    A(1, 0) = 1; A(1, 1) = 3; A(1, 2) = 1;
    A(2, 1) = 1; A(2, 2) = 2;

    // 右辺 b = (1, 2, 3)^T
    b.zeros(3, 1);
    b(0) = 1; b(1) = 2; b(2) = 3;

    // 連立一次方程式 A x = b を解く
    x = lss(A, b);
    std::cout << x << std::endl;

    // 固有値(E の対角)と固有ベクトル(V の列)
    eigsym(A, E, V);
    std::cout << E << std::endl;

    return 0;
}
```

コンパイルの例(`/path/to/libs` は `vcp/` を置いたディレクトリ):

```bash
g++ -std=c++20 -ffp-contract=off -frounding-math -I/path/to/libs example.cpp
```

### 必要なヘッダとコンパイル

区間演算や `kv::dd`・`kv::mpfr<N>` を使う例では、VCP Library とは別に
取得した kv ライブラリが include path から見える必要があります。

`matrix.hpp` は `vcp::matrix` 本体と基本演算を定義するヘッダです。
`matrix_assist.hpp` は、行列を使う上でよく利用する補助機能をまとめて
読み込むヘッダです。現在は初期化補助、型変換、ファイル入出力用の
`vcp_fio.hpp` と `vcp_portable_fio.hpp` などを読み込みます。
通常の利用では、`matrix.hpp` の後に `matrix_assist.hpp` を include する
ことを推奨します。


通常の行列計算:

```cpp
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>
```

BLAS/LAPACK を使う近似計算:

```cpp
#include <vcp/pdblas.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>
```

BLAS/LAPACK を使う `kv::dd` の高速近似計算:

```cpp
#include <kv/dd.hpp>

#include <vcp/pddblas.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>
```

`vcp::mats2<T>`（特殊化ヘッダなし。追加依存なし）:

```cpp
#include <vcp/mats2.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>
```

`vcp::mats2<double>`（double BLAS/LAPACK 特殊化を有効にした場合）:

```cpp
// tlapack_double.hpp は内部で tblas_double.hpp も include する
#include <vcp/tlapack/tlapack_double.hpp>

#include <vcp/mats2.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>
```

`vcp::mats2<kv::dd>`（kv::dd 特殊化を有効にした場合）:

```cpp
#include <kv/dd.hpp>

// tlapack_dd.hpp は内部で tblas_double.hpp, tblas_dd.hpp,
// tlapack_double.hpp も include するため、これだけで十分
#include <vcp/tlapack/tlapack_dd.hpp>

#include <vcp/mats2.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>
```

汎用の区間行列:

```cpp
#include <kv/interval.hpp>
#include <kv/rdouble.hpp>

#include <vcp/imats.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>
```

BLAS/LAPACK を利用する `kv::interval<double>` の区間行列:

```cpp
#include <kv/interval.hpp>
#include <kv/rdouble.hpp>

#include <vcp/pidblas.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>
```


`vcp::minimats<T>` を使う場合は、`matrix.hpp` の代わりに次を include します。

```cpp
#include <vcp/minimatrix.hpp>
```

BLAS/LAPACK を使う policy(`pdblas`・`pddblas`・`pidblas`、特殊化ヘッダを
include した `mats2`)は、BLAS/LAPACK とのリンクが必要です。外部の BLAS/LAPACK を
使わない場合は「外部 BLAS/LAPACK を使わない場合」の節を参照してください。リンクの
オプションの例は [blas_build.md](blas_build.md) にあります。

### policy の一覧と選び方

| Policy | 典型的な行列型 | 主な用途 |
| --- | --- | --- |
| `vcp::mats2<T>`(推奨) | `vcp::matrix<T, vcp::mats2<T> >` | tblas/tlapack を下請けとして使う汎用の近似計算。インクルード構成で特性が変わる |
| `vcp::mats<T>`(非推奨) | `vcp::matrix<T, vcp::mats<T> >` | 汎用の密行列計算。固有値計算などが不安定なため非推奨。`vcp::mats2<T>` に切り替えてください |
| `vcp::minimats<T>` | `vcp::matrix<T, vcp::minimats<T> >` | 四則と行列積などに機能を絞った密行列計算。`psa` 型など、ほかの policy では扱えない型を要素にするためのもの(`vcp/minimatrix.hpp` を include する) |
| `vcp::pdblas` | `vcp::matrix<double, vcp::pdblas>` | BLAS/LAPACK を使う高速な近似計算 |
| `vcp::pddblas` | `vcp::matrix<kv::dd, vcp::pddblas>` | double の BLAS/LAPACK を使う `kv::dd` の高速な近似計算 |
| `vcp::imats<T>` | `vcp::matrix<kv::interval<T>, vcp::imats<T> >` | 汎用の区間行列計算 |
| `vcp::imats<T, P>` | `vcp::matrix<kv::interval<T>, vcp::imats<T, P> >` | 中点計算などに policy `P` を使う区間行列計算 |
| `vcp::pidblas` | `vcp::matrix<kv::interval<double>, vcp::pidblas>` | BLAS/LAPACK と有向丸めを使う高速な区間 double 計算 |

汎用の近似計算 policy には `vcp::mats2<T>` を推奨します。`vcp::mats<T>` は
非推奨です。`vcp::mats<T>` の固有値計算(`eigsym` など)は不安定で、収束せずに計算が
終わらない入力があるためです。`vcp::mats<T>` を使っているプログラムは、`vcp::mats2<T>` に
切り替えてください(policy の名前を変えるだけで、同じ呼び出し方が使えます)。

`vcp::matrix<T>` の default policy は `vcp::mats2<T>` です。

```cpp
vcp::matrix<double> A;
vcp::matrix<double, vcp::mats2<double> > B;
```

この 2 つは同じ policy を使います。


汎用の近似計算には `vcp::mats2<T>` を使います。

```cpp
vcp::matrix<double, vcp::mats2<double> > A;
```

大きな `double` 行列で速度が必要な場合は `vcp::pdblas` を使います。

```cpp
vcp::matrix<double, vcp::pdblas> A;
```

`kv::dd`（double-double、約 32 桁）で速度が必要な場合は `vcp::pddblas` を
使います。アルゴリズムと制限は後述の
「`pddblas` の詳細」の節を参照してください。

```cpp
vcp::matrix<kv::dd, vcp::pddblas> A;
```

区間演算による包含が必要な場合は `vcp::imats<T>` を使います。

```cpp
typedef kv::interval<double> I;
vcp::matrix<I, vcp::imats<double> > A;
```

`vcp::imats<T, P>` の第 2 テンプレート引数 `P` には、精度保証付き
数値計算の内部で使う近似計算用の policy を指定します（省略時は
`vcp::mats2<T>`）。`P` が使われるのは、`lss` の近似逆行列や
`eigsym`/`eigsymge` の近似固有対といった近似計算だけで、包含の計算は
すべて `kv::interval<T>` の区間演算で行われます。そのため `P` の選択は
包含の成否・包含の幅・計算速度にだけ影響し、精度保証の正しさには
影響しません。

たとえば `kv::interval<kv::dd>` の精度保証付き数値計算で、近似計算に
`vcp::pddblas` を使う場合は次のようにします。

```cpp
typedef kv::interval<kv::dd> I;
vcp::matrix<I, vcp::imats<kv::dd, vcp::pddblas> > A;
```

特に固有値問題では、既定の `vcp::imats<kv::dd>` より高速になりやすいです。
詳細と制限は後述の
「`pddblas` の詳細」の節を参照してください。

`kv::interval<double>` で速度も必要な場合は `vcp::pidblas` を使います。

```cpp
typedef kv::interval<double> I;
vcp::matrix<I, vcp::pidblas> A;
```

`pidblas` は一部の演算で kv の `hwround` interface を通して
ハードウェア丸めモードを直接変更します。VCP 側ではその範囲を
`hwround_guard` で保護し、演算後に round-to-nearest へ戻します。

tblas/tlapack ベースの `vcp::mats2<T>` は、インクルードする特殊化ヘッダに
よって挙動が変わる点が特徴です。特殊化ヘッダなしでは追加の依存ライブラリ
なしに計算ができ、特殊化ヘッダを追加することで、`pdblas`・`pddblas` と同じく
BLAS/LAPACK を下請けにする高速計算に切り替わります。
`kv::mpfr<N>` など `double`・`kv::dd` 以外の型でも同じ policy インターフェース
を使える点も `pdblas`・`pddblas` との違いです。詳細は後述の
「`mats2` の詳細」の節を参照してください。

`vcp::minimats<T>` は、ほかの policy と違い、`vcp::matrix<T, vcp::minimats<T> >` という
別のクラスです。四則・行列積・転置・連結・`submatrix`・初期化だけを持ち、線形方程式・
逆行列・固有値・ノルム・要素ごとの関数・比較演算子は持ちません。`psa` 型など、
ほかの policy では扱えない型を要素にするための policy です。

policy ごとの違いは「早見表」の節にまとめ、機能ごとの節の「policy ごとの違い」に
詳しく書いています。


### 層の構成

`vcp::matrix` は、利用者が使う行列クラス、計算の方法を決める policy、policy が計算を
任せるカーネルの 3 つの層でできています。実線は計算を渡す先、点線は継承
（元の policy → それを継承した policy）を表します。

```mermaid
flowchart LR
  subgraph U["ユーザー層"]
    M["vcp::matrix"]
  end

  subgraph P["ポリシー層"]
    mats["mats(総称のループ)"]
    mats2["mats2(既定)"]
    pdblas["pdblas(double)"]
    pddblas["pddblas(kv::dd)"]
    imats["imats(区間)"]
    pidblas["pidblas(double の区間)"]
  end

  subgraph K["カーネル層"]
    tblas["tblas / tlapack(型によらない)"]
    tdd["tblas_dd / tlapack_dd(kv::dd の特殊化)"]
    tdouble["tblas_double / tlapack_double(double の特殊化)"]
    dbl["dblas_dlapack.hpp(BLAS/LAPACK の宣言)"]
    rd["rdblas / rdlapack(VCP の実装)"]
    rmat["rmatmul"]
    ext["外部の BLAS/LAPACK(MKL・OpenBLAS など)"]
  end

  M --> mats
  M --> mats2
  M --> pdblas
  M --> pddblas
  M --> imats
  M --> pidblas

  mats -. 継承 .-> mats2
  mats -. 継承 .-> pdblas
  mats -. 継承 .-> pddblas
  mats -. 継承 .-> imats
  imats -. 継承 .-> pidblas

  imats -->|近似計算は点のポリシー| mats2
  pidblas -->|近似計算と丸めつきの行列積| pdblas
  pddblas -->|double の計算| pdblas

  mats2 --> tblas
  tblas -->|double、特殊化ヘッダなし| rd
  tblas -->|double、特殊化ヘッダあり| tdouble
  tblas -->|kv::dd、特殊化ヘッダあり| tdd
  tdd -->|double の行列積など| tblas
  tdd -->|tlapack_dd は double の特殊化を取り込む| tdouble
  tdouble --> dbl
  pdblas --> dbl
  dbl -->|USE_VCP_BLAS / USE_VCP_LAPACK あり| rd
  dbl -->|なし| ext
  rd --> rmat
```

`vcp::minimats<T>` と `vcp::matrix<bool>` は、図に入れていません。カーネルの詳細は
[kernels/tblas.md](kernels/tblas.md)・[kernels/tlapack.md](kernels/tlapack.md)・
[kernels/rdblas.md](kernels/rdblas.md)・[kernels/rdlapack.md](kernels/rdlapack.md) を参照してください。

### 目次

- [早見表](#早見表)
- [行列の基本](#行列の基本)
- [演算](#演算)
- [比較演算子と bool 行列](#比較演算子と-bool-行列)
- [線形方程式と逆行列](#線形方程式と逆行列)
- [行列の分解](#行列の分解)
- [固有値問題](#固有値問題)
- [`imats`・`pidblas` の詳細](#imatspidblas-の詳細)
- [`pdblas` の詳細](#pdblas-の詳細)
- [`pddblas` の詳細](#pddblas-の詳細)
- [`mats2` の詳細](#mats2-の詳細)
- [外部 BLAS/LAPACK を使わない場合](#外部-blaslapack-を使わない場合)
- [ファイル入出力](#ファイル入出力)
- [エラー処理](#エラー処理)
- [OpenMP](#openmp)
- [関連するサンプル](#関連するサンプル)

「行列の基本」から「固有値問題」までの節は、どれも次の 4 つの小節から
なります。

- 機能の一覧: すべての呼び出し方、戻り値の型、失敗のときの振る舞い
- オプション: オプションの引数とその既定値
- 戻り値と例外: 結果の読み方
- policy ごとの違い: policy で何が変わるか

## 早見表

同じ呼び出し方が、policy によって何を計算するかの一覧です。表の中の語の意味は
次の通りです。

- VCP の実装: VCP の中の実装で計算します(近似計算)。
- BLAS/LAPACK: BLAS/LAPACK の関数を呼びます(近似計算)。
- 保証つき: 区間演算による包含を返します。
- 区間演算で実行(保証の主張なし): `mats` の計算を区間を要素にして行います。
  計算は区間演算で進みますが、結果が何かを保証するという主張はありません。
  この使い方は非推奨です。
- 使えない: コンパイルエラーになります。

`mats2` の列は、特殊化ヘッダを include しない場合です。特殊化ヘッダを include すると、
`double` と `kv::dd` では BLAS/LAPACK を呼びます(「`mats2` の詳細」の節)。

| 機能 | `mats2` | `mats`(非推奨) | `minimats` | `pdblas` | `pddblas` | `imats` | `pidblas` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 構成・大きさ・要素の読み書き・初期化・部分行列 | VCP の実装 | VCP の実装 | VCP の実装(`eye`・`rand`・`data`・`A({...}, {...})`・型の変換は使えない。部分行列は `submatrix` だけ) | VCP の実装 | VCP の実装 | VCP の実装(要素は区間) | VCP の実装(要素は区間) |
| 四則・スカラー倍・転置・連結 | VCP の実装 | VCP の実装 | VCP の実装 | VCP の実装 | VCP の実装 | 保証つき | 保証つき |
| 行列積 `A * B` | VCP の実装 | VCP の実装 | VCP の実装 | BLAS/LAPACK | BLAS/LAPACK(尾崎スキーム) | 保証つき | 保証つき(BLAS/LAPACK と有向丸め) |
| 要素ごとの関数(`abs`・`sqrt`・`exp` など)・`pow`・`sum`・`max`・`min` | VCP の実装 | VCP の実装 | 使えない | VCP の実装 | VCP の実装 | 保証つき | 保証つき |
| `normone` / `norminf` | VCP の実装 | VCP の実装 | 使えない | VCP の実装 | VCP の実装 | 保証つき(上端が上界) | 保証つき(上端が上界) |
| `normtwo` | VCP の実装 | VCP の実装 | 使えない | VCP の実装(固有値は LAPACK) | VCP の実装(固有値は LAPACK) | 保証つき(AᵀA の固有値の包含から計算。上端が上界) | 保証つき(AᵀA の固有値の包含から計算。上端が上界) |
| 比較演算子 | VCP の実装 | VCP の実装 | 使えない | VCP の実装 | VCP の実装 | kv の区間の比較 | kv の区間の比較 |
| `lss` | VCP の実装 | VCP の実装 | 使えない | BLAS/LAPACK | BLAS/LAPACK と残差反復 | 保証つき(解の包含) | 保証つき(解の包含) |
| `inv` | VCP の実装 | VCP の実装 | 使えない | BLAS/LAPACK | BLAS/LAPACK と残差反復 | 区間演算で実行(保証の主張なし。非推奨) | 区間演算で実行(保証の主張なし。非推奨) |
| `Cholesky` | VCP の実装 | VCP の実装 | 使えない | BLAS/LAPACK | BLAS/LAPACK と残差反復 | 区間演算で実行(保証の主張なし。非推奨) | 区間演算で実行(保証の主張なし。非推奨) |
| `lu` / `Trilu` / `qr` / `qr_Hessenberg` / `qr_Tridiag` / `HessenbergTrans` / `SymTridiagonalization` | VCP の実装 | VCP の実装 | 使えない | VCP の実装 | VCP の実装 | 区間演算で実行(保証の主張なし。非推奨) | 区間演算で実行(保証の主張なし。非推奨) |
| `eigsym`(固有値だけ) | VCP の実装 | VCP の実装 | 使えない | BLAS/LAPACK | BLAS/LAPACK と反復改良 | 保証つき(固有値の包含) | 保証つき(固有値の包含) |
| `eigsym`(固有ベクトルも) | VCP の実装 | VCP の実装 | 使えない | BLAS/LAPACK | BLAS/LAPACK と反復改良 | 使えない | 使えない |
| `eigsymge`(固有値だけ) | VCP の実装 | VCP の実装 | 使えない | BLAS/LAPACK | BLAS/LAPACK と反復改良 | 保証つき(固有値の包含) | 保証つき(固有値の包含) |
| `eigsymge`(固有ベクトルも) | VCP の実装 | VCP の実装 | 使えない | BLAS/LAPACK | BLAS/LAPACK と反復改良 | 使えない | 使えない |

## 行列の基本

行列要素は 0 始まりの添字で指定します。内部の格納は列優先で、`A(i, j)` は
`A.data()[i + A.rowsize() * j]` に対応します。

```cpp
vcp::matrix<double> A, B, C;

A.zeros(3, 3);
B.eye(3);

A(0, 0) = 2.0;
A(1, 1) = 3.0;
A(2, 2) = 4.0;

C = A + B;
C = A * B;
C = transpose(A);
```

### 機能の一覧

`T` は要素型です。「失敗のとき」の欄に例外の型を書いていないものは、失敗しません。

構成・大きさ:

| 呼び出し方 | 戻り値の型 | 失敗のとき |
| --- | --- | --- |
| `A.zeros(n)` / `A.zeros(r, c)` | `void` | --- |
| `A.ones(n)` / `A.ones(r, c)` | `void` | --- |
| `A.eye(n)` | `void` | --- |
| `A.rand(n)` / `A.rand(r, c)` | `void` | --- |
| `A.resize(r, c)` | `void` | 今より小さくすると `vcp::dimension_error` |
| `A.clear()` | `void` | --- |
| `A.rowsize()` / `A.columnsize()` | `int` | --- |
| `A.elementsize()` | `int` | 要素数が `int` に収まらないと `vcp::dimension_error` |
| `length(A)` | `int` | --- |

- 引数が 1 つの `zeros(n)`・`ones(n)`・`rand(n)` は n×n の行列を作ります。
- `rand` は、平均 0・分散 1 の正規分布の乱数で埋めます。
- `resize(r, c)` は大きくするだけで、増えた位置は 0 になります。
- `length(A)` は行数と列数の大きいほうです。

要素の読み書き:

| 呼び出し方 | 戻り値の型 | 失敗のとき |
| --- | --- | --- |
| `A(i, j)` | `T&`(const なら `T`) | 添字の範囲は検査しない |
| `A(k)` | `T&`(const なら `T`) | 添字の範囲は検査しない |
| `A[k]` | `T&`(const なら `T`) | 添字の範囲は検査しない |
| `A.data()` | `T*`(const なら `const T*`) | --- |
| `A.vecpointer()` | `const std::vector<T>&` | --- |

- `A(k)` と `A[k]` は、列優先に並べた k 番目の要素です。`A[k]` は添字が
  `vcp::index_t`(64 ビット)なので、要素数が `int` に収まらない行列でも使えます。
- 速さのため、`operator()` と `operator[]` は添字の範囲を検査しません。範囲を
  確かめたい場合は、呼び出し側で確かめてください。

部分行列:

| 呼び出し方 | 戻り値の型 | 失敗のとき |
| --- | --- | --- |
| `A.submatrix({...}, {...})` / `A({...}, {...})` | `vcp::matrix<T, P>` | 選び方が不正なら `vcp::index_error` |
| `A(i, {...})` / `A({...}, j)` | `vcp::matrix<T, P>` | 選び方が不正なら `vcp::index_error` |
| `A({...}, {...}) = B` | --- | 選び方が不正なら `vcp::index_error`、大きさが合わなければ `vcp::dimension_error` |
| `A({...}, {...}) = s` | --- | 選び方が不正なら `vcp::index_error` |

行・列の選び方(`{...}` の中)は次の 4 通りです。添字は 0 始まりです。

| 書き方 | 意味 |
| --- | --- |
| `{}` | すべての行(列) |
| `{i}` | i 番目だけ |
| `{a, b}` | a 番目から b 番目まで(両端を含む) |
| `{a, s, b}` | a 番目から s おきに、b 番目まで |

- 波括弧の付いた指定が 1 つでもあれば、結果は行列です。`A({1}, {2})` は
  1×1 の行列、`A(1, 2)` は要素です。
- `A({...}, {...}) = B` は、選んだ位置を B の値で置き換えます。
  `A({...}, {...}) = s` は、選んだ位置をすべてスカラー s にします。
- 非 const の行列で `auto x = A({0, 1}, {1, 2});` と書くと、x は部分行列の
  複製ではなく、A を指す書き込み用の代理オブジェクトになります。複製が必要なときは、
  `vcp::matrix<T, P>` の変数で受けてください。

型の変換:

| 呼び出し方 | 戻り値の型 | 失敗のとき |
| --- | --- | --- |
| `vcp::matrix<T2, P2> B = A;` / `B = A;` | --- | --- |
| `D = S;`(`S` は疎行列 `vcp::spmatrix`) | --- | --- |

- 要素型が同じで policy だけが違うときは、値をそのまま写します。
- 要素型が違うときは、要素ごとに `vcp::convert` で変換します。点の型どうしでは、
  精度の高い型への変換は厳密で、精度の低い型への変換は最近点への丸めです。点から
  区間への変換は元の値を含む区間になり、区間から点への変換は区間の中点を取ります。
- 疎行列から密行列へは代入で変換します(疎行列から密行列を初期化する書き方は
  ありません)。疎行列への変換は [spmatrix.md](spmatrix.md) の「密行列・他の型との
  変換」を参照してください。

出力:

| 呼び出し方 | 戻り値の型 | 失敗のとき |
| --- | --- | --- |
| `std::cout << A` | `std::ostream&` | --- |

行ごとに 1 行ずつ、要素を空白で区切って出力します。

### オプション

オプションの引数はありません。

### 戻り値と例外

- 例外の型の一覧は [error_handling.md](error_handling.md) を参照してください。
- 行列積では、1×1 の行列はスカラーとして扱われます(「演算」の節)。

### policy ごとの違い

| 機能 | `mats2`・`mats`・`pdblas`・`pddblas` | `minimats` | `imats`・`pidblas` |
| --- | --- | --- | --- |
| 構成・大きさ・要素の読み書き | 同じ | `eye`・`rand`・`data` は使えない | 同じ(要素は区間) |
| 部分行列 | 同じ | `A.submatrix({...}, {...})` だけ使える(`A({...}, {...})` の書き方は使えない) | 同じ |
| 型の変換 | 同じ | 使えない | 同じ |
| 出力 | 同じ | 右辺値(`std::cout << transpose(A)` など)だけ使える。変数を直接 `std::cout << A` とするとコンパイルエラー | 同じ(要素の区間を kv の形で出力) |

## 演算

### 機能の一覧

`A`・`B` は同じ要素型・同じ policy の行列、`s` はスカラー、`k` は `int` です。

四則:

| 呼び出し方 | 戻り値の型 | 失敗のとき |
| --- | --- | --- |
| `A + B` / `A - B` | `vcp::matrix<T, P>` | 大きさが合わなければ `vcp::dimension_error` |
| `A * B` | `vcp::matrix<T, P>` | 積の大きさが合わなければ `vcp::dimension_error` |
| `A + s` / `s + A` / `A - s` / `s - A` | `vcp::matrix<T, P>` | --- |
| `A * s` / `s * A` / `A / s` / `s / A` | `vcp::matrix<T, P>` | --- |
| `-A` / `+A` | `vcp::matrix<T, P>` | --- |
| `A += B` / `A -= B` / `A *= B` | `vcp::matrix<T, P>&` | 上と同じ |
| `A += s` / `A -= s` / `A *= s` / `A /= s` | `vcp::matrix<T, P>&` | --- |

- `A + s` などのスカラーとの演算は、要素ごとに行います。`s / A` は要素ごとの
  `s / A(i, j)` です。
- 行列積 `*` では、1×1 の行列はスカラーとして扱われます。1×1 の行列と行列の積は、
  スカラー倍です。`+`・`-` では 1×1 の行列もほかの行列と同じに扱われ、大きさが合わなければ
  `vcp::dimension_error` を投げます。
- 右辺値(一時オブジェクト)を渡すと、その記憶領域を再利用します。結果は同じです。

要素ごとの関数:

| 呼び出し方 | 戻り値の型 | 失敗のとき |
| --- | --- | --- |
| `abs(A)` / `sqrt(A)` / `sin(A)` / `cos(A)` / `exp(A)` / `log(A)` | `vcp::matrix<T, P>` | --- |
| `pow(A, k)` / `pow(A, s)` | `vcp::matrix<T, P>` | --- |
| `pow(s, A)` | `vcp::matrix<T, P>` | --- |
| `pow(A, B)` | `vcp::matrix<T, P>` | 大きさが合わなければ `vcp::dimension_error` |

- `pow` は要素ごとの冪です。行列の冪(行列の積の繰り返し)ではありません。
- 要素の値が関数の定義域の外のとき(`sqrt` に負の数など)の振る舞いは、要素型の
  関数に従います。

構造と集約:

| 呼び出し方 | 戻り値の型 | 失敗のとき |
| --- | --- | --- |
| `transpose(A)` | `vcp::matrix<T, P>` | 空の行列なら `vcp::state_error` |
| `ltransmul(A)` | `vcp::matrix<T, P>` | 空の行列なら `vcp::state_error` |
| `diag(A)` | `vcp::matrix<T, P>` | 空の行列なら `vcp::state_error` |
| `tril(A)` / `triu(A)` | `vcp::matrix<T, P>` | --- |
| `horzcat(A, B, ...)` | `vcp::matrix<T, P>` | 行数が合わなければ `vcp::dimension_error` |
| `vercat(A, B, ...)` | `vcp::matrix<T, P>` | 列数が合わなければ `vcp::dimension_error` |
| `sum(A)` / `max(A)` / `min(A)` | `vcp::matrix<T, P>` | 空の行列なら `vcp::state_error` |
| `normone(A)` / `norminf(A)` / `normtwo(A)` | `vcp::matrix<T, P>`(1×1) | 空の行列なら `vcp::state_error` |

- `ltransmul(A)` は `transpose(A) * A` です。
- `diag(A)` は、A の形で意味が変わります。1×1 ならそのまま、n×1 または 1×n なら
  n×n の対角行列、それ以外の r×c なら対角成分を並べた min(r, c)×1 の行列を返します。
- `tril(A)` は対角より上を 0 に、`triu(A)` は対角より下を 0 にした行列です。
- `horzcat(A, B, ...)` は `[A, B, ...]`、`vercat(A, B, ...)` は `[A; B; ...]` で、
  1 個以上の行列をいくつでも並べられます。
- `sum`・`max`・`min` は、行列には列ごとの値を 1×列数 の行列で返し、
  ベクトル(n×1 または 1×n)には 1×1 の行列を返します。
- `normone`・`norminf`・`normtwo` は 1×1 の行列を返します。値は
  `normone(A)(0)` のように取り出します。行列には作用素ノルム(最大列和・
  最大行和・最大特異値)、ベクトルにはベクトルのノルムを返します。`normtwo` は、
  行列には `transpose(A) * A` の最大固有値の平方根を計算します。

### オプション

オプションの引数はありません。

### 戻り値と例外

- 演算の結果は新しい行列です。引数の行列は変わりません(右辺値を渡した場合を除く)。
- 例外の型の一覧は [error_handling.md](error_handling.md) を参照してください。

### policy ごとの違い

| 機能 | `mats2`・`mats`・`pdblas`・`pddblas` | `minimats` | `imats`・`pidblas` |
| --- | --- | --- | --- |
| 四則・転置・連結 | 近似計算 | 近似計算 | 区間演算による包含 |
| 行列積 `A * B` | 近似計算(実装は「早見表」の節) | 近似計算 | 区間演算による包含(`pidblas` は BLAS と有向丸め) |
| `ltransmul(A)`・要素ごとの関数・`pow`・集約・`diag`・`tril`・`triu` | 近似計算 | 使えない | 区間演算による包含 |
| `normone`・`norminf` | 近似計算 | 使えない | 区間演算による包含(上端が上界) |
| `normtwo` | 近似計算 | 使えない | `transpose(A) * A` の固有値の包含から計算(上端が上界) |

区間演算の policy の `normtwo` は、固有値の包含を求める計算(「固有値問題」の節)を
使うので、その計算と同じ理由で `vcp::verification_error` を投げることがあります。

## 比較演算子と bool 行列

### 機能の一覧

`A`・`B` は同じ要素型・同じ policy の行列です。比較は要素ごとに行い、結果を
`vcp::mbool` で返します。

| 呼び出し方 | 意味 | 戻り値の型 | 失敗のとき |
| --- | --- | --- | --- |
| `A > B` | 要素ごとに `A(i,j) > B(i,j)` | `vcp::mbool` | 大きさが合わなければ `vcp::dimension_error` |
| `A >= B` | 要素ごとに `A(i,j) >= B(i,j)` | `vcp::mbool` | 同上 |
| `A < B` | 要素ごとに `A(i,j) < B(i,j)` | `vcp::mbool` | 同上 |
| `A <= B` | 要素ごとに `A(i,j) <= B(i,j)` | `vcp::mbool` | 同上 |
| `A == B` | 要素ごとに `A(i,j) == B(i,j)` | `vcp::mbool` | 同上 |
| `A != B` | 要素ごとに `A(i,j) != B(i,j)` | `vcp::mbool` | 同上 |


#### vcp::mbool

`vcp::mbool` は比較演算子の戻り値型です。`vcp::matrix<T,P>` と `vcp::matrix<bool>`
の中間に位置する型であり、比較結果を一時的に保持することを目的としています。
`vcp::matrix` の公開 API として外部から直接構築して使うことは想定されていません。

`vcp/mbool.hpp` で定義されており、`vcp/matrix.hpp` を include するだけで使えます。

集約関数:

| 関数 | 意味 |
| --- | --- |
| `all(R)` | 全要素が `true` なら `true` |
| `any(R)` | 1 つ以上の要素が `true` なら `true` |
| `none(R)` | 全要素が `false` なら `true` |

論理演算子（rvalue 最適化あり）:

| 式 | 意味 |
| --- | --- |
| `R1 && R2` | 要素ごとの論理積 → `mbool` |
| `R1 \|\| R2` | 要素ごとの論理和 → `mbool` |
| `!R` | 要素ごとの論理否定 → `mbool` |

形状の取得:

| 関数 | 意味 |
| --- | --- |
| `R.matstype()` | `'S'`（スカラ）/ `'R'`（行ベクトル）/ `'C'`（列ベクトル）/ `'M'`（行列） |
| `R.rowsize()` | 行数 |
| `R.columnsize()` | 列数 |
| `R.elementsize()` | 要素数 |

要素アクセス:

```cpp
bool b00 = R(0, 0);  // (i, j) でアクセス
bool b0  = R(0);     // 1 引数インデックスでもアクセス可能
```

```cpp
vcp::matrix<double> A, B;
A.zeros(2, 2); B.zeros(2, 2);
A(0,0)=1.0; A(1,0)=4.0; A(0,1)=2.0; A(1,1)=3.0;
B(0,0)=2.0; B(1,0)=3.0; B(0,1)=1.0; B(1,1)=3.0;

vcp::mbool R = (A > B);

if (all(R))  { /* A の全要素が B より大きい */ }
if (any(R))  { /* 少なくとも 1 要素は B より大きい */ }
if (none(R)) { /* A の全要素が B 以下 */ }

vcp::mbool S = (A == B);
vcp::mbool T = R && S;   // 複合条件
```

#### vcp::matrix<bool> への変換

`vcp::mbool` は `vcp::matrix<bool>` へ暗黙に変換できます。
比較結果を公開 API の bool 行列として扱いたい場合に使います。
rvalue の `mbool`（比較演算子の直接の戻り値）からは move で取得されます。

```cpp
vcp::matrix<bool> M = (A > B);  // mbool → matrix<bool>（move で取得）

vcp::mbool R = (A > B);
vcp::matrix<bool> M2 = R;       // mbool → matrix<bool>（copy で取得）
```

#### vcp::matrix<bool>

`vcp::matrix<bool>` は bool 値の行列を保持する公開 API 型です。
`vcp::matrix<T,P>` とは独立した特殊化として `vcp/matrix.hpp` で定義されており、
policy を持ちません。

初期化:

| 関数 | 意味 |
| --- | --- |
| `M.alltrue(n)` | n×n 全 `true` で初期化 |
| `M.alltrue(r, c)` | r×c 全 `true` で初期化 |
| `M.allfalse(n)` | n×n 全 `false` で初期化 |
| `M.allfalse(r, c)` | r×c 全 `false` で初期化 |

集約・論理演算（`vcp::mbool` と同一のインターフェース）:

| 関数/演算子 | 意味 |
| --- | --- |
| `all(M)` | 全要素が `true` |
| `any(M)` | 1 要素以上が `true` |
| `none(M)` | 全要素が `false` |
| `M1 && M2` | 要素ごとの論理積 → `matrix<bool>` |
| `M1 \|\| M2` | 要素ごとの論理和 → `matrix<bool>` |
| `!M` | 要素ごとの論理否定 → `matrix<bool>` |

その他:

| 関数 | 意味 |
| --- | --- |
| `M.flip()` | 全要素の論理反転 |
| `M.resize(r, c)` | サイズ拡大（縮小は不可） |
| `M.clear()` | 内容を解放 |

```cpp
vcp::matrix<bool> M = (A > B);

vcp::matrix<bool> N = !M;
vcp::matrix<bool> L = M && N;  // 全 false
vcp::matrix<bool> U = M || N;  // 全 true

if (all(U)) { /* ... */ }
```

### オプション

オプションの引数はありません。

### 戻り値と例外

- 比較演算子は、2 つの行列の大きさが合わなければ `vcp::dimension_error` を
  投げます。
- `vcp::mbool` と `vcp::matrix<bool>` は比較結果を格納するコンテナであり、
  要素の比較そのものには関与しません。

### policy ごとの違い

| policy | 比較の意味 |
| --- | --- |
| `mats2`・`mats`・`pdblas`・`pddblas` | 要素型の比較演算子 |
| `minimats` | 使えない |
| `imats`・`pidblas` | kv の区間の比較演算子 |

`kv::interval<T>` を要素型とする行列では、要素ごとの比較は `kv::interval<T>` の
`operator>` などがそのまま呼ばれます。その意味は kv ライブラリの仕様に従い、
浮動小数点型と異なる場合があります。kv ライブラリのドキュメントを参照してください。

## 線形方程式と逆行列

`lss(A, b)` は `A x = b` を解き、`inv(A)` は逆行列を返します。

```cpp
vcp::matrix<double, vcp::pdblas> A, b, x, R;

A.rand(100);
b.rand(100, 1);

x = lss(A, b);
R = inv(A);
```

区間行列でも同じ名前で使えます。区間行列の `lss` は解の包含を返します。

```cpp
typedef kv::interval<double> I;

vcp::matrix<I, vcp::pidblas> A, b, x;

A.rand(100);
b.rand(100, 1);

x = lss(A, b);
```

### 機能の一覧

`A` は n×n の行列、`b`・`x` は n×k の行列(k は右辺の数)です。

| 呼び出し方 | 戻り値の型 | 失敗のとき |
| --- | --- | --- |
| `x = lss(A, b)` | `vcp::matrix<T, P>` | 大きさが合わなければ `vcp::dimension_error`。解けないときは policy による(下の表) |
| `lss(A, b, x)` | `void` | 同上 |
| `R = inv(A)` | `vcp::matrix<T, P>` | 正方でなければ `vcp::dimension_error`。逆行列を求められないときは policy による(下の表) |

- `b` の列が複数あるときは、列ごとの解を並べた n×k の行列を返します。
- 引数の行列は変わりません(右辺値を渡した場合を除く)。

### オプション

オプションの引数はありません。

### 戻り値と例外

解けないとき(特異な行列など)の振る舞いは policy で違います。

| policy | 解けないとき |
| --- | --- |
| `mats` | 例外を投げない。解の要素が `inf` や `nan` になる |
| `mats2` | `vcp::domain_error` |
| `pdblas`・`pddblas` | `vcp::lapack_error` |
| `imats`・`pidblas`(`lss`) | 十分条件が成り立たなければ `vcp::verification_error`(「`imats`・`pidblas` の詳細」の節)。中点の行列が特異なときは、その前に近似計算の policy `P` の `inv` が失敗し、`P` の例外(`mats2` なら `vcp::domain_error`、`pdblas`・`pddblas` なら `vcp::lapack_error`)を投げる |
| `imats`・`pidblas`(`inv`) | 0 を含む区間で割ると、kv の区間演算が `std::domain_error` を投げる |

### policy ごとの違い

| policy | `lss` | `inv` |
| --- | --- | --- |
| `mats` | 部分ピボット選択つきの LU 分解(VCP の実装) | 同じ LU 分解で単位行列を右辺にして解く |
| `mats2` | tlapack の `tgesv`(「`mats2` の詳細」の節) | tlapack の `tgetrf`・`tgetri` |
| `pdblas` | LAPACK の `dgesv` | LAPACK の `dgetrf`・`dgetri` |
| `pddblas` | double の LU 分解と残差反復(「`pddblas` の詳細」の節) | 単位行列を右辺とする同じ残差反復 |
| `imats`・`pidblas` | 解の包含(保証つき) | `mats` の計算を区間演算で実行(保証の主張なし。非推奨) |
| `minimats` | 使えない | 使えない |

Newton 法で非線形方程式を解く場合は、`matrix` で残差ベクトルと
ヤコビ行列を作り、`vcp::Newton` に渡す形になります。詳しくは
[newton.md](newton.md) を参照してください。

## 行列の分解

```cpp
vcp::matrix<double> A, R, L, U, Q, H;
vcp::matrix<int> ip;

R = Cholesky(A);        // transpose(R) * R = A(R は上三角)
lu(A, L, U, ip);        // 行を ip の順に並べ替えた A が L * U
qr(A, Q, H);            // A = Q * H(H は上三角)
```

### 機能の一覧

`A` は n×n の行列です。`ip` は `vcp::matrix<int>`(n×1)で、置換を表します。

| 呼び出し方 | 戻り値の型 | 失敗のとき |
| --- | --- | --- |
| `R = Cholesky(A)` | `vcp::matrix<T, P>` | 対称でなければ `vcp::domain_error`。正定値でないときは policy による(下の表) |
| `lu(A, L, U, ip)` | `void` | 正方でなければ `vcp::dimension_error` |
| `lu(A, LU, ip)` | `void` | 同上 |
| `lu(A, ip)` | `void` | 同上 |
| `Trilu(A, LU, ip)` | `void` | 同上 |
| `qr(A, Q, R)` | `void` | 同上 |
| `qr_Hessenberg(A, Q, R)` | `void` | 同上 |
| `qr_Tridiag(A, Q, R)` | `void` | 同上 |
| `H = HessenbergTrans(A)` | `vcp::matrix<T, P>` | 同上 |
| `T3 = SymTridiagonalization(A)` | `vcp::matrix<T, P>` | 同上 |

- `Cholesky(A)` は、`transpose(R) * R = A` を満たす上三角行列 R を返します。
- `lu(A, L, U, ip)` は、部分ピボット選択つきの LU 分解です。A の k 行目に
  `ip(k)` 行目を持ってきた行列が `L * U` になります。L は対角が 1 の下三角行列、
  U は上三角行列です。
- `lu(A, LU, ip)` は、L(対角を除く)と U を 1 つの行列 LU にまとめて返します。
  行は入れ替えずに格納され、LU の `ip(k)` 行目が因子の k 行目です。`lu(A, ip)` は、A 自身を LU に書き換えます。
- `Trilu(A, LU, ip)` は、三重対角行列のための LU 分解です。
- `qr(A, Q, R)` は Householder 変換による QR 分解で、`A = Q * R` です。
  `qr_Hessenberg` と `qr_Tridiag` は、A が Hessenberg 行列・三重対角行列のときの
  QR 分解です。
- `HessenbergTrans(A)` は A を Hessenberg 行列に、`SymTridiagonalization(A)` は
  対称行列 A を三重対角行列に、Householder 変換で相似変換した行列を返します。

### オプション

オプションの引数はありません。

### 戻り値と例外

`Cholesky` で、行列が正定値でないときの振る舞いは policy で違います。

| policy | 正定値でないとき |
| --- | --- |
| `mats` | 例外を投げない。「error : negative value in sqrt」と表示し、結果の要素が `nan` になる |
| `mats2` | `vcp::domain_error` |
| `pdblas`・`pddblas` | `vcp::lapack_error` |
| `imats`・`pidblas` | 「error : negative value in sqrt」と表示したあと、kv の区間演算が `std::domain_error` を投げる |

`lu`・`qr` などは、点の policy では特異な行列でも例外を投げません。分解の途中で 0 で割ると、
結果の要素が `inf` や `nan` になります。`imats`・`pidblas` では、0 を含む区間で割ると、kv の区間演算が
`std::domain_error` を投げます。

### policy ごとの違い

| policy | `Cholesky` | `lu`・`Trilu`・`qr`・`qr_Hessenberg`・`qr_Tridiag`・`HessenbergTrans`・`SymTridiagonalization` |
| --- | --- | --- |
| `mats` | VCP の実装 | VCP の実装 |
| `mats2` | tlapack の `tpotrf` | `mats` と同じ |
| `pdblas` | LAPACK の `dpotrf` | `mats` と同じ |
| `pddblas` | double の Cholesky 分解と残差補正 | `mats` と同じ |
| `imats`・`pidblas` | `mats` の計算を区間演算で実行(保証の主張なし。非推奨) | `mats` の計算を区間演算で実行(保証の主張なし。非推奨) |
| `minimats` | 使えない | 使えない |

## 固有値問題

対称行列の固有値:

```cpp
vcp::matrix<double, vcp::pdblas> A, E;

A.rand(100);
A = transpose(A) + A;

eigsym(A, E);
```

固有ベクトルも必要な場合:

```cpp
vcp::matrix<double, vcp::pdblas> A, E, V;

A.rand(100);
A = transpose(A) + A;

eigsym(A, E, V);
```

一般化対称固有値問題 `A x = λ B x`(B は対称正定値):

```cpp
vcp::matrix<double, vcp::pdblas> A, B, E;

A.rand(100);
B.rand(100);

A = transpose(A) + A;
B = ltransmul(B);

eigsymge(A, B, E);
```

### 機能の一覧

`A`・`B` は n×n の対称行列です。

| 呼び出し方 | 戻り値の型 | 失敗のとき |
| --- | --- | --- |
| `eigsym(A, E)` / `eigsym(A, E, itep)` | `void` | 対称でなければ `vcp::domain_error`。そのほかは policy による(下の表) |
| `eigsym(A, E, V)` / `eigsym(A, E, V, itep)` | `void` | 同上 |
| `eigsymge(A, B, E)` / `eigsymge(A, B, E, itep)` | `void` | A・B が対称でなければ `vcp::domain_error`。そのほかは policy による(下の表) |
| `eigsymge(A, B, E, V)` / `eigsymge(A, B, E, V, itep)` | `void` | 同上 |

- E は n×n の行列で、対角に固有値が並びます(対角の外は 0)。
- V は n×n の行列で、第 j 列が E の (j, j) 要素の固有値の固有ベクトルです。

### オプション

| 引数 | 既定値 | 意味 |
| --- | --- | --- |
| `itep` | 1 | 反復改良の回数の上限。`pddblas` だけが使い、ほかの policy では使われない(kv::dd 特殊化を include した `mats2<kv::dd>` も使わない) |

### 戻り値と例外

| policy | 固有値の並び | 計算に失敗したとき |
| --- | --- | --- |
| `mats` | 決まっていない | 例外を投げない。`eigsymge` で B が正定値でないときは `vcp::domain_error`。収束しない入力では計算が終わらないことがある(非推奨の理由。`mats2` に切り替えてください) |
| `mats2` | 昇順 | `vcp::domain_error` |
| `pdblas`・`pddblas` | 昇順 | `vcp::lapack_error` |
| `imats`・`pidblas` | 昇順(近似計算の固有値の並び) | 十分条件が成り立たなければ `vcp::verification_error` |

### policy ごとの違い

| policy | 固有値だけ | 固有ベクトルも |
| --- | --- | --- |
| `mats` | 三重対角化と QR 法(VCP の実装)。`eigsymge` は B の Cholesky 分解で標準の固有値問題に直して解く | 同じ |
| `mats2` | tlapack の `tsyev`・`tsygv`(「`mats2` の詳細」の節) | 同じ |
| `pdblas` | LAPACK の `dsyev`・`dsygv` | LAPACK の `dsyevd`・`dsygvd` |
| `pddblas` | double の固有対と荻田-相島の反復改良法(「`pddblas` の詳細」の節) | 同じ |
| `imats`・`pidblas` | 固有値の包含(保証つき) | 使えない(コンパイルエラー) |
| `minimats` | 使えない | 使えない |

## `imats`・`pidblas` の詳細

`vcp::imats<T, P>` は区間行列の精度保証付き計算の policy です。`vcp::pidblas` は
`vcp::imats<double, vcp::pdblas>` を継承し、行列積を BLAS と有向丸めで計算します。
`imats` の `P`(近似計算に使う policy)の選び方は「policy の一覧と選び方」の節を
参照してください。

### 精度保証が付く計算と付かない計算

| 計算 | 保証 |
| --- | --- |
| 四則・行列積・要素ごとの関数・集約・ノルム | 区間演算による包含 |
| `lss` | 解の包含 |
| `eigsym`・`eigsymge`(固有値だけ) | 固有値の包含 |
| `inv`・`Cholesky`・`lu`・`qr` など | 保証の主張なし(`mats` の計算を区間演算で実行。非推奨) |
| `eigsym`・`eigsymge`(固有ベクトルも) | 使えない |

区間の幅を持つ行列では、区間に含まれるすべての行列についての包含を返します。

### `lss`

近似逆行列 R を点の policy `P` で求め、十分条件 ‖I − RA‖∞ < 1 を区間演算で
確かめます。その値を標準出力に次の形で表示します。

```text
Linear solver Check || I - RA || < 1: 値 < 1 ?
```

十分条件が成り立てば解の包含を返し、成り立たなければ `vcp::verification_error` を
投げます。

### `eigsym`・`eigsymge`

点の policy `P` で近似の固有対を求め、その誤差を区間演算で評価して、各固有値の
包含を E の対角に返します。十分条件が成り立たなければ `vcp::verification_error` を
投げます。`eigsymge` の包含は次の文献の定理 3 に基づきます。

- S. Miyajima, "Numerical enclosure for each eigenvalue in generalized eigenvalue
  problem", Journal of Computational and Applied Mathematics, Vol. 236,
  pp. 2545-2552, 2012.

## `pdblas` の詳細

`vcp::pdblas`、`vcp::pddblas`、`vcp::pidblas` は、選択された演算で
BLAS/LAPACK routine を呼びます。

重要な点:

- `pdblas` の要素型は `double` です。
- `pddblas` の要素型は `kv::dd` です(「`pddblas` の詳細」の節)。
- `pidblas` の要素型は `kv::interval<double>` です。
- 利用プログラムは BLAS/LAPACK または MKL とリンクする必要があります。外部ライブラリを使わない場合は「外部 BLAS/LAPACK を使わない場合」の節を参照してください。
- LAPACK routine が非ゼロの `info` を返した場合、`vcp::lapack_error` を投げます。
- 一部の演算は破壊的で、例外発生時に入力行列がすでに上書きされている場合があります。

大きな行列を扱う用途を優先し、VCP は失敗時に必ず元の行列を保存するための
丸ごとのコピーを標準では行いません。

MKL の推奨リンクオプションや、Apple Silicon Mac で丸めモード変更可能な
OpenBLAS を使う設定例は [blas_build.md](blas_build.md) を参照してください。

## `pddblas` の詳細

`vcp::pddblas` は、要素型 `kv::dd`（double-double、仮数部約 106 bit、
約 32 桁）の行列計算を、double の BLAS/LAPACK routine を使って
高速かつ高精度に行う近似計算 policy です。`vcp::mats<kv::dd>` を継承し、
`vcp::pdblas` と同じメソッド（行列積、線形方程式、逆行列、Cholesky 分解、
固有値問題、一般化固有値問題）を override しています。

```cpp
#include <kv/dd.hpp>

#include <vcp/pddblas.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>

vcp::matrix<kv::dd, vcp::pddblas> A, b, x;
```

### 使用しているアルゴリズム

| 演算 | アルゴリズム |
| --- | --- |
| 行列積 `A * B`, `ltransmul(A)` | 尾崎スキーム（error-free transformation による行列分割） |
| 線形方程式 `lss(A, b)` | double の LU 分解（`dgetrf`/`dgetrs`）+ Newton 法型の残差反復 |
| 逆行列 `inv(A)` | 単位行列を右辺とする上記の残差反復 |
| Cholesky 分解 `Cholesky(A)` | double の `dpotrf` + 残差反復による Cholesky factor の改良 |
| 対称固有値問題 `eigsym` | double の `dsyevd` + 荻田-相島の反復改良法 |
| 一般化対称固有値問題 `eigsymge` | double の `dsygvd` + 荻田-相島の反復改良法（B 内積を使う形） |

行列積は尾崎スキーム
（K. Ozaki, T. Ogita, S. Oishi, S. M. Rump,
"Error-free transformations of matrix multiplication by using fast routines
of matrix multiplication and its applications",
Numerical Algorithms, Vol. 59, pp. 95-118, 2012）を `kv::dd` に
適用したものです。dd 行列を行ごと・列ごとのスケーリングで複数の double
行列（スライス）の和に分割し、スライス同士の積を `dgemm` で計算します。
分割幅はスライス積の `dgemm` が丸め誤差なしで計算されるように選んであり、
誤差ゼロの `dgemm` 結果を dd 演算で総和することで、ほぼ dd 精度の
行列積が `dgemm` 数十回分のコストで得られます。

線形方程式は、まず double に丸めた係数行列を `dgetrf` で LU 分解して
double 精度の近似解を求め、その後 `b - A x` の残差（尾崎スキームで
高精度に計算）を `dgetrs` で解いて解を修正する残差反復を、dd 精度に
収束するまで繰り返します。LU 分解は最初の 1 回だけで、反復中は前進後退
代入と残差計算のみを行います。

固有値問題は、まず `dsyevd`（一般化問題は `dsygvd`）で double 精度の
近似固有対を求め、荻田-相島の反復改良法で固有値と固有ベクトルを
同時に高精度化します。

- T. Ogita, K. Aishima, "Iterative refinement for symmetric eigenvalue
  decomposition", Japan Journal of Industrial and Applied Mathematics,
  Vol. 35, pp. 1007-1035, 2018,
  DOI: <https://doi.org/10.1007/s13160-018-0310-3>
- T. Ogita, K. Aishima, "Iterative refinement for symmetric eigenvalue
  decomposition II: clustered eigenvalues", Japan Journal of Industrial and
  Applied Mathematics, Vol. 36, pp. 435-459, 2019,
  DOI: <https://doi.org/10.1007/s13160-019-00348-4>

よく離れた固有値では、1 回の反復で正しい桁数がほぼ倍増する（二次収束する）
ため、2 回の反復で dd 精度に到達することが多いです。近接・重複した固有値は
組にまとめ、組ごとにシフトした小さな固有値問題を double で解いて固有ベクトルを
取り直します（2 番目の文献の方法）。反復の後に正規直交化を行い、固有値を
Rayleigh 商から計算し直して昇順に並べます。反復内の行列積はすべて
尾崎スキームで計算します。一般化問題では B 内積
（`transpose(X) * B * X = I` の正規化）を使う同じ形の反復を行います。

`eigsym`/`eigsymge` の `itep` 引数は反復回数の上限です。内部では上限を
`max(6, itep)` 回とし、更新量が dd の丸め単位に対して十分小さくなった時点で
反復を終えます（指定した回数だけ必ず反復するわけではありません）。

### 精度保証付き数値計算での利用

`vcp::pddblas` 自体は近似計算 policy ですが、`vcp::imats<T, P>` の
第 2 テンプレート引数（近似計算用 policy）に指定することで、
`kv::interval<kv::dd>` の精度保証付き数値計算に利用できます。

```cpp
#include <kv/interval.hpp>
#include <kv/rdouble.hpp>
#include <kv/dd.hpp>
#include <kv/rdd.hpp>

#include <vcp/pddblas.hpp>
#include <vcp/imats.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>

typedef kv::interval<kv::dd> I;
vcp::matrix<I, vcp::imats<kv::dd, vcp::pddblas> > A, b, x;
```

`vcp::imats` で `P` が使われるのは近似計算（`lss` の近似逆行列、
`eigsym`/`eigsymge` の近似固有対など）だけで、包含の計算はすべて
`kv::interval<kv::dd>` の区間演算で行われるため、精度保証の正しさは
保たれます。また、`vcp::imats` 自身は丸めモードを変えません。

特に固有値問題では、既定の `vcp::imats<kv::dd>` と比べて検証が高速に
なりやすいです。

精度保証付き数値計算で使う場合の留意点:

- 初期近似を double で計算する制限（「注意点と制限」の小節）はそのまま残ります。
  条件数が約 `1e16` を超える問題では近似逆行列が破綻し、
  `||R A - I|| < 1` などの検証条件が成立せず
  `vcp::verification_error` になることがあります。その場合は既定の
  `vcp::imats<kv::dd>` や `kv::mpfr<N>` 系の利用を検討してください。
- 包含の計算自体は `kv::interval<kv::dd>` の区間演算のままなので、
  行列サイズが大きい場合の全体の実行時間は区間演算部が支配的に
  なります。`pddblas` が高速化するのは近似計算の部分です。

### 注意点と制限

- `pddblas` は近似計算 policy です。結果は高精度ですが、
  精度保証（包含）は行いません。包含が必要な場合は区間演算の policy を
  使ってください。
- 初期近似を double で計算するため、double で解けない問題は解けません。
  たとえば線形方程式では、係数行列の条件数が約 `1e16` を超えると
  double の LU 分解が数値的に破綻し、残差反復が収束せず、dd 精度どころか
  解そのものが得られない（または `vcp::lapack_error` が投げられる）ことが
  あります。残差反復で改善できるのは、おおよそ
  `条件数 × 1e-16 < 1` を満たす問題に限られます。条件数がそれを超える
  問題では、特殊化ヘッダなしの `vcp::mats2<kv::dd>`（dd 精度のままの LU 分解）や
  `kv::mpfr<N>` などの高精度型の利用を検討してください。
- 固有値問題で固有値が近接・重複している場合も、残差
  `||A V - B V Lambda||` と正規直交性 `||V^T B V - I||` は dd 精度に近い値まで
  改良され、固有値は昇順で返ります。ただし、間隔が非常に小さい固有値の組の中の
  個々の固有ベクトルは、もともと摂動に敏感で（間隔に反比例）、個々の
  固有ベクトルの精度は間隔に依存します。
- 得られた解の精度は、`b - A x` などの残差を `pddblas` の高精度な
  行列積で計算して確認することを推奨します。
- 行列要素の絶対値が極端に大きい（`1e300` 程度を超える）場合、
  尾崎スキームの分割で指数部が overflow するため正しく動作しません。
- `pdblas` と同様、LAPACK routine が非ゼロの `info` を返した場合は
  `vcp::lapack_error` を投げます。
- 利用プログラムは BLAS/LAPACK または MKL とリンクする必要があり、
  `kv::dd` を使うため kv ライブラリの include path も必要です。

線形方程式と固有値問題は、`vcp::mats<kv::dd>` より高速になりやすいです。
行列積は `dgemm` を数十回呼ぶため、`vcp::pdblas`（double）より遅くなりやすいですが、
`vcp::mats<kv::dd>` よりは高速になりやすく、丸め誤差も小さくなりやすいです。

## `mats2` の詳細

`vcp::mats2<T>` は、tblas（テンプレート版 BLAS、`vcp/tblas/`）と
tlapack（テンプレート版 LAPACK、`vcp/tlapack/`）を下請けとして使う
近似計算 policy です。`vcp::mats<T>` を継承し、行列積・線形方程式・逆行列・
Cholesky 分解・対称固有値問題・一般化対称固有値問題をオーバーライドしています。
その他の演算（要素ごとの演算、生成、整形、集約など）は `mats<T>` から継承します。

```cpp
#include <vcp/mats2.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>

vcp::matrix<double, vcp::mats2<double> > A, b, x;

A.rand(100);
b.rand(100, 1);
x = lss(A, b);
```

### インクルード構成と動作モード

`mats2<T>` の最大の特徴は、どの特殊化ヘッダをインクルードするかによって
計算の実装が変わる点です。`mats2.hpp` と `matrix.hpp` は特殊化ヘッダを
インクルードしないため、利用者が明示的に選択します。特殊化ヘッダは任意です。
インクルードしないとき、`T=double` は VCP の double BLAS/LAPACK
(`vcp/vblas/` の rdblas と `vcp/vlapack/` の rdlapack)で、`double` 以外の型は
汎用実装で動きます。どちらも外部 BLAS/LAPACK は不要です。外部 BLAS/LAPACK を
リンクして特殊化ヘッダをインクルードすると、その BLAS/LAPACK が使われます。

#### モード 1: 特殊化ヘッダなし（追加依存なし）

```cpp
#include <vcp/mats2.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>
```

外部 BLAS/LAPACK は不要です。`T=double` のときは、`vcp/tblas/tblas.hpp` と
`vcp/tlapack/tlapack.hpp` が VCP の double BLAS/LAPACK(`vcp/vblas/` の rdblas と
`vcp/vlapack/` の rdlapack)を呼びます。`kv::dd`、`kv::mpfr<N>` など、`double` 以外で
`tlapack` が対象とする型 `T` のときは、tblas・tlapack の汎用 C++ 実装が使われます。

#### モード 2: double BLAS/LAPACK 特殊化（`T=double` のとき BLAS/LAPACK を下請けにする）

```cpp
// tlapack_double.hpp は内部で tblas_double.hpp も include する
#include <vcp/tlapack/tlapack_double.hpp>

#include <vcp/mats2.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>
```

`T=double` のとき、`vcp::pdblas` と同じく、外部の BLAS/LAPACK を下請けにします。
失敗のときに投げる例外は `vcp::domain_error` で、`vcp::pdblas` の `vcp::lapack_error` とは違います。
外部 BLAS/LAPACK または Intel MKL とのリンクが必要です
（`-DUSE_VCP_BLAS -DUSE_VCP_LAPACK` 指定時は不要）。

#### モード 3: kv::dd 特殊化（`T=kv::dd` のとき double の BLAS/LAPACK を下請けにする）

```cpp
#include <kv/dd.hpp>

// tlapack_dd.hpp は内部で tblas_double.hpp, tblas_dd.hpp,
// tlapack_double.hpp も include するため、これだけで十分
#include <vcp/tlapack/tlapack_dd.hpp>

#include <vcp/mats2.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>
```

モード 2 の内容を含んだ上で、さらに `T=kv::dd` のとき、double の BLAS/LAPACK を
使って `kv::dd` の行列計算を行います。`vcp::pddblas` と考え方は同じですが、別の実装です
(`itep` も使いません)。外部 BLAS/LAPACK または Intel MKL、
および kv ライブラリが必要です。

### 使用するアルゴリズム

`mats2<T>` が tblas/tlapack を通じて呼び出す演算は以下の通りです。

| 演算 | モード 1、`T=double` | モード 1、`double` 以外(汎用実装) | double 特殊化（モード 2） | kv::dd 特殊化（モード 3） |
| --- | --- | --- | --- | --- |
| 行列積 `A * B` | rdblas `rdgemm` | tblas 汎用 `tgemm<T>` | BLAS `dgemm_` | 尾崎スキーム（`tgemm<kv::dd>`）|
| `transpose(A)*A` | rdblas `rdsyrk` | tblas 汎用 `tsyrk<T>` | BLAS `dsyrk_` | 尾崎スキーム（`tsyrk<kv::dd>`）|
| 線形方程式 `lss(A, b)` | rdlapack `rdgesv` | tlapack 汎用 `tgesv<T>` | LAPACK `dgesv_` | double 初期解 + kv::dd 残差反復 |
| 逆行列 `inv(A)` | rdlapack `rdgetrf/rdgetri` | tlapack 汎用 `tgetrf/tgetri<T>` | LAPACK `dgetrf_/dgetri_` | double LU + kv::dd 残差反復 |
| Cholesky 分解 | rdlapack `rdpotrf` | tlapack 汎用 `tpotrf<T>` | LAPACK `dpotrf_` | double Cholesky + kv::dd 残差補正 |
| 対称固有値 `eigsym` | rdlapack `rdsyevd`（固有ベクトルつき、分割統治法）・`rdsyev`（固有値のみ） | tlapack 汎用 `tsyev<T>`（QR 法） | LAPACK `dsyevd_`（固有ベクトルつき、分割統治法）・`dsyev_`（固有値のみ） | double 初期固有対（`dsyevd_`）+ kv::dd 残差反復 |
| 一般化対称固有値 `eigsymge` | rdlapack `rdsygvd`（固有ベクトルつき、分割統治法）・`rdsygv`（固有値のみ） | tlapack 汎用 `tsygv<T>`（QR 法） | LAPACK `dsygvd_`（固有ベクトルつき、分割統治法）・`dsygv_`（固有値のみ） | double 初期固有対（`dsygvd_`）+ kv::dd 残差反復 |

### 精度保証付き数値計算での利用

`vcp::mats2<T>` 自体は近似計算 policy ですが、`vcp::imats<T, P>` の
第 2 テンプレート引数に指定することで、区間演算による精度保証付き数値計算に
利用できます。

モード 2（double 特殊化有効）の `mats2<double>` を使う
`imats<double, mats2<double> >` は、`vcp::imats<double, vcp::pdblas>` と同じく、
近似計算に外部の BLAS/LAPACK を使います。

```cpp
#include <kv/interval.hpp>
#include <kv/rdouble.hpp>

#include <vcp/tlapack/tlapack_double.hpp>

#include <vcp/imats.hpp>
#include <vcp/mats2.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>

typedef kv::interval<double> I;
vcp::matrix<I, vcp::imats<double, vcp::mats2<double> > > A, b, x;
```

モード 3（kv::dd 特殊化有効）の `mats2<kv::dd>` を使うと、
`vcp::imats<kv::dd, vcp::pddblas>` と同じく、近似計算に double の BLAS/LAPACK を使います。

```cpp
#include <kv/interval.hpp>
#include <kv/rdouble.hpp>
#include <kv/dd.hpp>
#include <kv/rdd.hpp>

#include <vcp/tlapack/tlapack_dd.hpp>

#include <vcp/imats.hpp>
#include <vcp/mats2.hpp>
#include <vcp/matrix.hpp>
#include <vcp/matrix_assist.hpp>

typedef kv::interval<kv::dd> I;
vcp::matrix<I, vcp::imats<kv::dd, vcp::mats2<kv::dd> > > A, b, x;
```

### pdblas・pddblas との比較

| | `vcp::pdblas` / `vcp::pddblas` | `vcp::mats2<T>` |
| --- | --- | --- |
| 内部実装 | 外部 BLAS/LAPACK(`-DUSE_VCP_BLAS`・`-DUSE_VCP_LAPACK` 指定時は `vcp/vblas/`・`vcp/vlapack/`) | `vcp/tblas/`・`vcp/tlapack/` |
| 下請けの切り替え方法 | リンクする外部 BLAS/LAPACK、またはコンパイルフラグ（`-DUSE_VCP_BLAS` 等） | インクルードする特殊化ヘッダで切り替え |
| 外部依存（デフォルト） | BLAS/LAPACK またはその代替 | なし（汎用モード） |
| 対象型 | `double` 固定（pdblas）/ `kv::dd` 固定（pddblas） | 任意の `T`（特殊化は `double` と `kv::dd`） |
| 下請け | — | モード 2・3 で、`pdblas`・`pddblas` と同じく BLAS/LAPACK を下請けにする(例外の型と実装は違う) |

### 注意点と制限

- `mats2<bool>` は利用できません（`static_assert` でコンパイルエラーになります）。
- 区間型（`kv::interval<T>`）を `T` にすると、コンパイルはできますが、`lss` などが実行のときに
  失敗します(単位行列でも kv の `std::domain_error`)。区間演算には `vcp::imats<T, vcp::mats2<T> >` を使ってください。
- `tlapack` は `kv::interval<T>` を対象としないため、`T` は `double`、
  `kv::dd`、`kv::mpfr<N>` などの点の型に限定されます。
- モード 3（kv::dd 特殊化）の制限は `vcp::pddblas` と同様です。
  初期近似を double で計算するため、条件数が約 `1e16` を超える問題では
  残差反復が停滞することがあります。

## 外部 BLAS/LAPACK を使わない場合

`-DUSE_VCP_BLAS`・`-DUSE_VCP_LAPACK` を使います。

`-DUSE_VCP_BLAS` と `-DUSE_VCP_LAPACK` をコンパイル時に指定すると、
`vcp::pdblas`・`vcp::pidblas`・`vcp::pddblas` が外部 BLAS/LAPACK ライブラリを
必要とせず、`vcp/vblas/dblas.hpp` と `vcp/vlapack/dlapack.hpp` の純 C++ 実装([kernels/vblas.md](kernels/vblas.md)・[kernels/dlapack.md](kernels/dlapack.md))
（丸めモード対応 BLAS/LAPACK）を内部で使用します。これらの policy は
共通ヘッダー `vcp/dblas_dlapack.hpp` を経由して、BLAS/LAPACK 宣言と
backend 選択を共有しています。

| フラグ | 効果 |
| --- | --- |
| `-DUSE_VCP_BLAS` | BLAS 関数（`dgemm_` 等）を `vcp/vblas/dblas.hpp` で提供。外部 BLAS リンク不要 |
| `-DUSE_VCP_LAPACK` | LAPACK 関数（`dgesv_`、`dsyev_` 等）を `vcp/vlapack/dlapack.hpp` で提供。外部 LAPACK リンク不要 |
| 両方 | 外部 BLAS/LAPACK のどちらも不要 |

固有ベクトルつきの `eigsym`・`eigsymge` は、`pdblas` と、double 特殊化が有効な `mats2<double>` では
分割統治法の `dsyevd_`・`dsygvd_` を呼びます（固有値だけのとき、または作業領域の長さが int に収まらない大きな n のときは `dsyev_`・`dsygv_`）。
`pddblas` と、kv::dd 特殊化が有効な `mats2<kv::dd>` は、固有値だけのときも内部で固有ベクトルを求めるため、`dsyevd_`・`dsygvd_` を呼びます。
`-DUSE_VCP_LAPACK` のときの `dsyevd_`・`dsygvd_` は丸めモード指定つきの実装で、
`dsyev_`・`dsygv_`（QR 法）より遅いことがあります。`double` 以外の型で特殊化を使わない `mats2<T>` は QR 法（`tsyev`・`tsygv`）を使います。

MKL や OpenBLAS がない環境でも次のようにコンパイルできます。

```bash
g++ -std=c++20 -I/path/to/libs -O3 -march=native -ffp-contract=off -frounding-math -DNDEBUG -DKV_FASTROUND \
    -DUSE_VCP_BLAS -DUSE_VCP_LAPACK \
    example.cpp -lmpfr -fopenmp
```

`-DUSE_VCP_BLAS` のみで BLAS だけ、`-DUSE_VCP_LAPACK` のみで LAPACK だけを
置き換えることもできます。

注意点:

- `vcp/vblas/dblas.hpp` と `vcp/vlapack/dlapack.hpp` は `vcp/` 内の `vblas/`、`vlapack/`
  サブディレクトリに配置されています。`-I` で親ディレクトリを指定すれば
  `<vcp/vblas/dblas.hpp>` としてインクルードできます。
- `vcp/dblas_dlapack.hpp` は `pdblas` / `pidblas` / `pddblas` の内部実装用の
  共通ヘッダーです。通常の利用では `vcp/pdblas.hpp`、`vcp/pidblas.hpp`、
  `vcp/pddblas.hpp` をインクルードしてください。
- VCP Library の精度保証付き計算（`vcp::pidblas`）において、有向丸めで呼ばれる
  BLAS 関数は `dgemm_`・`dgemv_`・`dsyrk_`・`ddot_`（`pdblas` の行列積）です。
  `vcp/vblas/dblas.hpp` の BLAS 関数はすべて呼び出し時点の
  丸めモードを自動的に読み取るため、`kv::hwround::roundup()` / `rounddown()` で
  丸めモードを設定してから呼び出す既存のコードと正しく連携します。

## ファイル入出力

行列の保存と読み込みには、従来形式の `save/load` と、環境間移行向けの
`save_portable/load_portable` があります。

```cpp
vcp::save(A, "A");
vcp::load(B, "A");

vcp::save_portable(A, "A");
vcp::load_portable(B, "A");
```

従来形式は既存の `.matrix_*` ファイルとの互換性を保つ形式です。
portable 形式は `.vcpmat` に保存し、型情報、payload byte size、CRC64 を
持つ binary 形式です。詳細は [file_io.md](file_io.md) を参照してください。

## エラー処理

Matrix 関連のエラーは `vcp::error` 派生の例外で通知されます。区間行列の policy(`imats`・`pidblas`)では、
このほかに kv の区間演算が `std::domain_error` を投げることがあります(0 を含む区間での割り算、
負の数を含む区間の平方根など)。

```cpp
#include <vcp/error.hpp>

try {
    x = lss(A, b);
} catch (const vcp::dimension_error& e) {
    std::cerr << "dimension error: " << e.what() << std::endl;
} catch (const vcp::error& e) {
    std::cerr << "VCP error: " << e.what() << std::endl;
}
```

| 例外 | 意味 |
| --- | --- |
| `vcp::dimension_error` | 行列サイズの不一致 |
| `vcp::index_error` | 添字や部分行列範囲の誤り |
| `vcp::state_error` | 対応していない行列状態や policy 状態 |
| `vcp::domain_error` | 対称性など数学的仮定の破れ |
| `vcp::numerical_error` | 数値計算の失敗（`verification_error`・`backend_error` の親） |
| `vcp::verification_error` | 精度保証の検証条件の失敗 |
| `vcp::backend_error` | 外部 backend や下位 routine のエラー |
| `vcp::blas_error` | BLAS 関連のエラー |
| `vcp::lapack_error` | LAPACK routine が非ゼロの `info` を返した |
| `vcp::io_error` | ファイル入出力やバイナリ形式のエラー |

## OpenMP

コンパイラが OpenMP を有効にしている場合、VCP 内部の一部ループは
OpenMP で並列化されます。

全体で無効化する場合:

```bash
-DVCP_NOMP
```

`-DVCP_NOMP` は、`vcp/vblas/` の BLAS 実装（`-DUSE_VCP_BLAS`・`-DUSE_VCP_LAPACK` のときと、
特殊化ヘッダを include しない `double` の tblas・tlapack から呼ばれるとき）の並列化も止めます。

Matrix、tblas（`mats2<T>` の行列積など）、rdblas（`vcp/vblas/`）、Fourier、Legendre など、部分的に無効化する場合:

```bash
-DVCP_MATS_NOMP
-DVCP_TBLAS_NOMP
-DVCP_RDBLAS_NOMP
-DVCP_FOURIER_NOMP
-DVCP_LEGENDRE_NOMP
```

`-DVCP_TBLAS_NOMP` は `-DVCP_RDBLAS_NOMP` も定義します（特殊化ヘッダを include しない `double` の tblas・tlapack は
`vcp/vblas/` の実装を呼ぶため）。

これらのマクロが止めるのは、VCP の中の OpenMP です。外部の BLAS/LAPACK（MKL・OpenBLAS など）に
渡した計算の並列化は止まりません。その BLAS の設定（スレッド数の環境変数など）で制御してください。

外側の利用者コードで OpenMP 並列化を行う場合は、内側の VCP ループを
無効化することで nested OpenMP を避けられます。

## 関連するサンプル

| ファイル | 内容 |
| --- | --- |
| `test_matrix/test_matrix.cpp` | 基本的な行列操作 |
| `test_matrix/test_matrixbool.cpp` | `vcp::matrix<bool>` と比較演算子の確認 |
| `test_matrix/test_interval_matrix.cpp` | 区間行列の例 |
| `test_matrix/Check_OpenMP.cpp` | OpenMP 関連の確認 |
| `test_matrix/Check_pdblas_rounding.cpp` | `pdblas` と丸めの確認 |
| `test_matrix/Check_pidblas_rounding.cpp` | `pidblas` と丸めの確認 |
| `test_PDE/test_newton1.cpp` | `vcp::Newton` の最小例 |
| `test_PDE/test_newton2_Emden.cpp` | Legendre 基底を使う Newton 法の例 |
| `test_PDE/test_Emden.cpp` | PDE の基本的な使い方の例 |
| `test_PDE/test_Emden_NOLTA2021.cpp` | NOLTA 2021 論文に紐づく Emden 問題の例 |
| `test_PDE/test_Emden_Numerische_Mathematik2020.cpp` | Numerische Mathematik 2020 論文に紐づく Emden 問題の例 |
| `test_PDE/test_Allen_Cahn.cpp` | 非線形 PDE の例 |
