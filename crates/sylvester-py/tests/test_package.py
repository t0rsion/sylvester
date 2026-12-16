"""The package shim, the version, and the typing stubs."""

import ast
import inspect
import pathlib
from importlib import metadata

import sylvester
import sylvester._sylvester as extension


def test_the_version_matches_the_distribution():
    assert sylvester.__version__ == metadata.version("sylvester")


def test_the_shim_and_the_extension_export_the_same_names():
    exported = {name for name in dir(extension) if not name.startswith("_")}
    assert set(sylvester.__all__) == exported | {"__version__"}


def parsed_stub():
    path = pathlib.Path(sylvester.__file__).with_name("__init__.pyi")
    return ast.parse(path.read_text(encoding="utf-8"))


def public_members(node):
    """The public methods and properties the stub declares for a class."""
    return {
        member.name
        for member in node.body
        if isinstance(member, ast.FunctionDef) and not member.name.startswith("_")
    }


def test_the_stub_declares_exactly_the_exported_classes_and_functions():
    tree = parsed_stub()
    for node in tree.body:
        if isinstance(node, ast.AnnAssign) and not node.target.id.startswith("_"):
            assert hasattr(sylvester, node.target.id), node.target.id
    stub_classes = {
        node.name for node in tree.body if isinstance(node, ast.ClassDef)
    }
    stub_functions = {
        node.name for node in tree.body if isinstance(node, ast.FunctionDef)
    }
    classes = {
        name
        for name in sylvester.__all__
        if isinstance(getattr(sylvester, name), type)
    }
    functions = {
        name
        for name in sylvester.__all__
        if name != "__version__" and callable(getattr(sylvester, name))
    } - classes
    assert stub_classes == classes
    assert stub_functions == functions


def test_the_stub_and_the_runtime_agree_on_the_members_of_each_class():
    runtime = {
        name: getattr(sylvester, name)
        for name in sylvester.__all__
        if isinstance(getattr(sylvester, name), type)
    }
    for node in parsed_stub().body:
        if not isinstance(node, ast.ClassDef):
            continue
        cls = runtime[node.name]
        if issubclass(cls, BaseException):
            # Exception attributes are set when the error is raised, and the
            # inherited members belong to BaseException.
            continue
        actual = {name for name in dir(cls) if not name.startswith("_")}
        assert public_members(node) == actual, node.name
        for member in node.body:
            if isinstance(member, ast.FunctionDef) and member.name in actual:
                prop = any(ast.unparse(d) == "property" for d in member.decorator_list)
                assert prop == inspect.isdatadescriptor(getattr(cls, member.name)), (
                    node.name, member.name
                )


def test_the_exception_stub_declares_the_runtime_hierarchy():
    for node in parsed_stub().body:
        if not isinstance(node, ast.ClassDef):
            continue
        cls = getattr(sylvester, node.name)
        if not issubclass(cls, BaseException):
            continue
        declared = [ast.unparse(base) for base in node.bases]
        actual = [base.__name__ for base in cls.__bases__]
        assert declared == actual, node.name


def test_the_package_ships_the_typing_marker():
    assert pathlib.Path(sylvester.__file__).with_name("py.typed").is_file()


def test_every_class_names_the_package_it_lives_in():
    for name in sylvester.__all__:
        value = getattr(sylvester, name)
        if isinstance(value, type):
            assert value.__module__ == "sylvester", name
