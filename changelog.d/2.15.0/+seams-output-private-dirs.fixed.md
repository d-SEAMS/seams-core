Each seams output test case that writes files now uses a directory of its own, so parallel and repeated runs no longer share `../output` or fixed paths under the system temporary directory.
