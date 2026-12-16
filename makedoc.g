LoadPackage( "AutoDoc" );
AutoDoc( rec( scaffold := true,
              autodoc := rec(
                              scan_dirs := [".", "doc", "lib", "examples"]
                             ),
              extract_examples := true
            ) );
QUIT;
