# Checks that a test environment of a read-only (installed) package can be activated.

using Pkg, Test
include("../activate_test_env.jl")

let
    package_dir = mktempdir()
    project_dir = joinpath(package_dir, "test", "extensions")
    mkpath.([joinpath(package_dir, "src"), project_dir])
    write(joinpath(package_dir, "src", "InstalledPackage.jl"), "module InstalledPackage end")
    package_id = "InstalledPackage = \"0d9ffb1f-6c0c-4b5c-9d3a-0b1f5c1f7a11\""
    write(
        joinpath(package_dir, "Project.toml"),
        "name = \"InstalledPackage\"\nuuid = \"0d9ffb1f-6c0c-4b5c-9d3a-0b1f5c1f7a11\"\nversion = \"1.0.0\"\n"
    )
    project_file = joinpath(project_dir, "Project.toml")
    write(project_file, "[deps]\n$(package_id)\n")
    chmod(project_file, 0o444)
    contents = read(project_file, String)

    original_project = Base.active_project()
    try
        env = activate_test_env(project_dir; package_dir)
        @test realpath(dirname(Base.active_project())) == realpath(env)
        @test realpath(Base.find_package("InstalledPackage")) ==
            realpath(joinpath(package_dir, "src", "InstalledPackage.jl"))
        @test read(project_file, String) == contents
    finally
        Pkg.activate(original_project)
    end
end
