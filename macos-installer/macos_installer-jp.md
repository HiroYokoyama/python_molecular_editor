# MoleditPy macOS アプリバンドル

## 概要

MoleditPyは、Windows、macOS、Linuxで動作する、Python製の分子エディタです。シンプルで直感的に操作できます。
このページでは、macOS用のアプリ`MoleditPy.app`を配布しています。Python本体と必要なライブラリがすべて含まれているため、Pythonのインストールや`pip install`は不要です。

![](../img/screenshot.png)

## このバージョンについて

このパッケージは、全OS共通の`moleditpy`パッケージから作成しています。GUIにはPySide6-Essentialsを使用しており、Open Babelは含まれていません。

対応しているのは**Apple Silicon（arm64）搭載のMacのみ**です。また、アドホック署名のみで、Appleの公証（notarization）は受けていません。Intel Macをお使いの場合や、すべての機能を使いたい場合は、`pip`でインストールしてください（[macOSへのインストール手順](https://github.com/HiroYokoyama/python_molecular_editor/wiki/Installation-for-macOS-JP)）。

注意: このパッケージには`pip`が含まれていないため、追加のPythonパッケージが必要なプラグインは使えません。また、**起動してもターミナルは開かない**ため、コンソール出力はログファイルで確認する必要があります。詳しくは[制限事項](#制限事項)をご覧ください。

## ダウンロード

最新リリースのページを開き、「Assets」からApple Silicon用の `MoleditPy_*_macos_arm64.zip` をダウンロードしてください。

[MoleditPy の最新リリース](https://github.com/HiroYokoyama/python_molecular_editor/releases/latest)

## インストール手順

1.  **ダウンロード**
    上のリンクからZIPファイルをダウンロードします。Safariでは自動的に展開されます。ほかのブラウザでは、ダウンロードしたファイルをダブルクリックして展開してください。

2.  **アプリケーションフォルダへ移動**
    `MoleditPy.app`を`アプリケーション`フォルダにドラッグしてください。

3.  **初回起動**
    `MoleditPy.app`を右クリック（またはControlキーを押しながらクリック）して**開く**を選択し、表示されるダイアログで再度**開く**をクリックします。

    ※ 公証を受けていないアプリのため、最初にダブルクリックで開こうとするとmacOSにブロックされます。上の手順で一度開けば、次回からはダブルクリックで起動できます。

    ※ 「"MoleditPy"は壊れているため開けません」と表示される場合は、ターミナルで次のコマンドを実行し、ダウンロード時に付いた隔離属性を解除してください。

    ```bash
    xattr -dr com.apple.quarantine /Applications/MoleditPy.app
    ```

4.  **完了**
    通常のmacOSアプリと同じように起動でき、Dockにも追加できます。

## 制限事項

Python環境ごと1つのアプリにまとめているため、次の3つの制限があります。

1.  **追加のパッケージが必要なプラグインは使えません。**
    `pip`が含まれていないため、MoleditPyに含まれていないライブラリ（`PySCF`や`SciPy`など）を使うプラグインは動作しません。含まれているライブラリだけで動くプラグインは、問題なく使えます。

2.  **ターミナルは開きません。**
    起動時のメッセージ、警告、トレースバックなど、Pythonのコンソール出力は画面に表示されません。`moleditpy-installer`で作成した`MoleditPy.app`は、出力を確認できるようターミナル経由で起動するため、この点が異なります。

    出力を確認するには、ログファイル機能を使ってください。

      * **Settings ▸ Other ▸ `Save log to file (~/.moleditpy/moleditpy.log)`** を有効にします。詳細な情報が必要な場合は`Enable DEBUG level logging`も有効にしてください。
      * ログ設定の変更は再起動後に有効になります。
      * ログは`~/.moleditpy/moleditpy.log`に書き出されます（ローテーションあり、最大1MB×3）。
      * コンソール.appで開くか、ターミナルでリアルタイムに確認できます。

        ```bash
        tail -f ~/.moleditpy/moleditpy.log
        ```

    ログファイルを有効にすると、エラーダイアログにもファイルの場所が表示されます。不具合を報告する際は、事前に有効にしておくと原因を調べやすくなります。

3.  **ファイルは関連付けられません。**
    `.pmeprj`や`.mol`ファイルをダブルクリックしても、このアプリでは開きません。アプリの**File ▸ Open**から開いてください。`.pmeprj`を関連付けたい場合は、`pip`と`moleditpy-installer`でインストールしてください。

## アンインストール方法

「アプリケーション」フォルダの`MoleditPy.app`をゴミ箱に入れてください。設定、プラグイン、ログは`~/.moleditpy`に保存されています。これらも不要な場合は、このフォルダも削除してください。

## 動作環境

  * **OS**: macOS 11 Big Sur以降（macOS 14以降を推奨）
  * **プロセッサ**: Apple Silicon（M1以降）
  * **メモリ**: 4GB以上推奨

## 免責事項

本ソフトウェアの使用によって生じたいかなる損害についても、開発者は責任を負いません。ご自身の責任でご利用ください。
