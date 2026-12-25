{
  description = "d-SEAMS C++ engine (libyodaLib) and the seams CLI";

  inputs.nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
  inputs.nixpkgsIntelDarwin.url = "github:NixOS/nixpkgs/nixpkgs-26.05-darwin";

  outputs =
    { self, nixpkgs, nixpkgsIntelDarwin }:
    let
      inherit (nixpkgs) lib;
      systems = [
        "x86_64-linux"
        "aarch64-linux"
        "x86_64-darwin"
        "aarch64-darwin"
      ];
      forAllSystems = lib.genAttrs systems;
      pkgsFor =
        system:
        if system == "x86_64-darwin" then
          nixpkgsIntelDarwin.legacyPackages.${system}
        else
          nixpkgs.legacyPackages.${system};
    in
    {
      packages = forAllSystems (
        system:
        let
          pkgs = pkgsFor system;
          # Rust 1.95 and LLVM 21 agree on the x86 VNNI intrinsic in rgsafemath.
          rustTools =
            if system == "x86_64-linux" then
              nixpkgsIntelDarwin.legacyPackages.${system}.rustPackages_1_95
            else
              pkgs;
          seams = pkgs.callPackage ./nix/package.nix {
            inherit (rustTools) cargo rustc;
            python3 = if system == "x86_64-darwin" then pkgs.python313 else pkgs.python314;
            robinMap = pkgs.robin-map;
            vulkanLoader = pkgs.vulkan-loader;
          };
        in
        {
          inherit seams;
          default = seams;
        }
      );

      apps = forAllSystems (system: {
        default = {
          type = "app";
          program = "${self.packages.${system}.default}/bin/seams";
          meta.description = "Run the seams engine CLI";
        };
      });

      checks = forAllSystems (system: {
        seams = self.packages.${system}.default;
        default = self.checks.${system}.seams;
      });

      devShells = forAllSystems (
        system:
        let
          pkgs = pkgsFor system;
        in
        {
          default = pkgs.mkShell {
            name = "seams-core-dev";
            inputsFrom = [ self.packages.${system}.default ];
            # A Meson debug build compiles with -O0. The fortified headers of
            # glibc warn without optimization, and the C tests stop at a warning.
            hardeningDisable = [ "fortify" ];
            packages = with pkgs; [
              gdb
              ccache
              clang-tools
            ];
          };
        }
      );

      formatter = forAllSystems (system: (pkgsFor system).nixfmt);
    };
}
