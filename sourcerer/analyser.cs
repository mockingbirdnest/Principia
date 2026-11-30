using System.Collections.Generic;
using System.Diagnostics;
using System.Text.RegularExpressions;
using static principia.sourcerer.Parser;

namespace principia {
namespace sourcerer {

// A comparer for string arrays that's useful for includes.
public class StringArrayComparer : IComparer<string[]> {
  public int Compare(string[]? left, string[]? right) {
    if (left == null) {
      return right == null ? 0 : -1;
    } else if (right == null) {
      return 1;
    }
    int i = 0;
    while (i < left.Length && i < right.Length) {
      int i_compare = string.CompareOrdinal(left[i], right[i]);
      if (i_compare != 0) {
        return i_compare;
      }
      ++i;
    }
    return left.Length - right.Length;
  }
}

public class IncludeComparer : IComparer<Include> {
  public int Compare(Include? left, Include? right) {
    if (left == null) {
      return right == null ? 0 : -1;
    } else if (right == null) {
      return 1;
    }
    return new StringArrayComparer().Compare(left.path, right.path);
  }
}

// A class for extracting information from a syntactic tree.  Does not change
// the tree.
public class Analyser {
  // Returns the list of exported (public) declarations in `node` and its
  // descendants.  Note that internal namespace do *not* export their
  // declarations.
  public static List<Declaration> CollectExportedDeclarations(Node node) {
    var exported_declarations = new List<Declaration>();
    foreach (Node child in node.children) {
      if (child is Namespace ns) {
        if (!ns.is_internal) {
          exported_declarations.AddRange(CollectExportedDeclarations(child));
        }
      } else if (child is Declaration decl) {
        exported_declarations.Add(decl);
      }
    }
    return exported_declarations;
  }


  // Given a `using_declaration` and map from (exported) declarations to the
  // file where they are declared, returns the file where the name referenced by
  // the using declaration is declared.
  public static File? FindFileReferencedByUsingDeclaration(
      UsingDeclaration using_declaration,
      Dictionary<Declaration, File> declaration_to_file) {
    var referenced_name = using_declaration.name;
    var referenced_innermost_namespace =
        using_declaration.full_name.Split("::")[^2];
    foreach (var pair in declaration_to_file) {
      var declaration = pair.Key;
      // Poor man's name resolution.
      if (declaration.name == referenced_name &&
          declaration.parent is Namespace ns &&
          ns.name == referenced_innermost_namespace) {
        return pair.Value;
      }
    }
    return null;
  }

  // Returns the list of top-level includes in `file`.
  public static List<Include> FindIncludes(File file, Node? stop = null) {
    var includes = new List<Include>();
    bool after_cpp_if = false;
    bool after_cpp_else = false;
    foreach (Node child in file.children) {
      if (child == stop) {
        break;
      } else if (child is PreprocessorDirective cpp) {
        if (cpp.is_if) {
          after_cpp_if = true;
          after_cpp_else = false;
        } else if (cpp.is_else) {
          after_cpp_if = false;
          after_cpp_else = true;
        } else if (cpp.is_endif) {
          after_cpp_if = false;
          after_cpp_else = false;
        } else if (cpp.is_define &&
                   Regex.IsMatch(cpp.defined_symbol, "PRINCIPIA_.*_HPP_")) {
          // The #define of the include guard effectively ends the list of
          // conditional includes.
          after_cpp_if = false;
          after_cpp_else = false;
        }
      } else if (child is Include inc) {
        includes.Add(inc);
        // Mark the includes that occur immediately after a preprocessor #if or
        // #else as conditional.
        inc.is_conditional = after_cpp_if || after_cpp_else;
      }
    }
    return includes;
  }

  // Returns the list of innermost namespaces found in `node` and its
  // descendants.
  public static List<Namespace> FindInnermostNamespaces(Node node) {
    var innermost_namespaces = new List<Namespace>();
    foreach (Node child in node.children) {
      if (child is Namespace ns) {
        var nested_namespaces = FindInnermostNamespaces(child);
        if (nested_namespaces.Count == 0) {
          innermost_namespaces.Add(ns);
        } else {
          innermost_namespaces.AddRange(nested_namespaces);
        }
      }
    }
    return innermost_namespaces;
  }

  // Returns the list of outermost namespaces found in `file`.
  public static List<Namespace> FindOutermostNamespaces(File file) {
    var outermost_namespaces = new List<Namespace>();
    foreach (Node child in file.children) {
      if (child is Namespace ns) {
        outermost_namespaces.Add(ns);
      }
    }
    return outermost_namespaces;
  }

  // Returns the legacy internal namespaces found in `node` and it descendants.
  // A legacy internal namespace is one whose name starts with "internal_".

  public static List<Namespace> FindLegacyInternalNamespaces(Node node) {
    var legacy_internal_namespaces = new List<Namespace>();
    foreach (Node child in node.children) {
      if (child is Namespace internal_namespace &&
          internal_namespace.name.StartsWith("internal_")) {
        legacy_internal_namespaces.Add(internal_namespace);
      } else if (child is Namespace ns) {
        legacy_internal_namespaces.AddRange(
            FindLegacyInternalNamespaces(child));
      }
    }
    return legacy_internal_namespaces;
  }

  // Returns the using declarations found in `node` and its descendants.  If
  // `internal_only` is true, only using declarations from internal namespaces
  // are returned.
  public static List<UsingDeclaration> FindUsingDeclarations(
      Node node,
      bool internal_only,
      bool external_only = false) {
    Debug.Assert(!(internal_only && external_only));
    var internal_using_declarations = new List<UsingDeclaration>();
    foreach (Node child in node.children) {
      if (child is Namespace ns) {
        if ((!ns.is_internal && !internal_only) ||
            (ns.is_internal && !external_only)) {
          foreach (Node grandchild in child.children) {
            if (grandchild is UsingDeclaration ud) {
              internal_using_declarations.Add(ud);
            }
          }
        }
        internal_using_declarations.AddRange(
            FindUsingDeclarations(child, internal_only, external_only));
      }
    }
    return internal_using_declarations;
  }

  // Returns the using directives found in `node` and its descendants.  If
  // `internal_only` is true, only using declarations from internal namespaces
  // are returned.
  public static List<UsingDirective> FindUsingDirectives(
      Node node,
      bool internal_only) {
    var internal_using_directives = new List<UsingDirective>();
    foreach (Node child in node.children) {
      if (child is Namespace ns) {
        if (ns.is_internal || !internal_only) {
          foreach (Node grandchild in child.children) {
            if (grandchild is UsingDirective ud) {
              internal_using_directives.Add(ud);
            }
          }
        }
        internal_using_directives.AddRange(
            FindUsingDirectives(child, internal_only));
      }
    }
    return internal_using_directives;
  }
}

} // namespace sourcerer
} // namespace principia
