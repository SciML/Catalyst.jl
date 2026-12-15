using Pkg

# `Pkg.develop` writes to the active project file, and the test folder of an installed package
# is read-only, so the environment is set up in a temporary copy. The file contents are copied
# because `cp` would keep the read-only mode.
function activate_test_env(project_dir; package_dir = dirname(@__DIR__))
    env = mktempdir()
    write(joinpath(env, "Project.toml"), read(joinpath(project_dir, "Project.toml")))
    Pkg.activate(env)
    Pkg.develop(PackageSpec(path = package_dir))
    Pkg.instantiate()
    return env
end
