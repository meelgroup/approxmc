{
  description = "Approximate model counter";
  inputs = {
    nixpkgs.url = "github:nixos/nixpkgs/nixpkgs-unstable";
    # meel-cadiback is not used by approxmc directly, but our deps
    # (cryptominisat, arjun) pull it in. Declare it here as a single anchor
    # so the whole tree shares one instead of duplicating it in flake.lock.
    meel-cadiback = {
      url = "github:meelgroup/cadiback/main";
      inputs.nixpkgs.follows = "nixpkgs";
    };
    cryptominisat = {
      url = "github:msoos/cryptominisat/master";
      inputs.nixpkgs.follows = "nixpkgs";
      inputs.meel-cadiback.follows = "meel-cadiback";
    };
    sbva = {
      url = "github:meelgroup/sbva/master";
      inputs.nixpkgs.follows = "nixpkgs";
    };
    treedecomp = {
      url = "github:meelgroup/treedecomp/main";
      inputs.nixpkgs.follows = "nixpkgs";
    };
    arjun = {
      url = "github:meelgroup/arjun/master";
      inputs.nixpkgs.follows = "nixpkgs";
      inputs.meel-cadiback.follows = "meel-cadiback";
      inputs.meel-cadical.follows = "meel-cadiback/meel-cadical";
      inputs.cryptominisat.follows = "cryptominisat";
      inputs.sbva.follows = "sbva";
      inputs.treedecomp.follows = "treedecomp";
    };
  };
  outputs =
    {
      self,
      nixpkgs,
      meel-cadiback,
      arjun,
      cryptominisat,
      sbva,
      treedecomp,
    }:
    let
      inherit (nixpkgs) lib;
      systems = lib.intersectLists lib.systems.flakeExposed lib.platforms.linux;
      forAllSystems = lib.genAttrs systems;
      nixpkgsFor = forAllSystems (system: nixpkgs.legacyPackages.${system});
      fs = lib.fileset;
      approxmc-package =
        {
          stdenv,
          cmake,
          autoPatchelfHook,
          pkg-config,
          fetchFromGitHub,
          gmp,
          mpfr,
          zlib,
          cryptominisat,
          arjun,
          sbva,
          treedecomp,
          gtest,
        }:
        stdenv.mkDerivation {
          name = "approxmc";
          src = fs.toSource {
            root = ./.;
            fileset = fs.unions [
              ./CMakeLists.txt
              ./cmake
              ./src
              ./tests/CMakeLists.txt
              ./tests/simpletest.cpp
              ./tests/test_helper.h
              ./approxmcConfig.cmake.in
              ./pyproject.toml
            ];
          };
          nativeBuildInputs = [
            cmake
            autoPatchelfHook
            pkg-config
          ];
          cmakeFlags = [
            "-Dcryptominisat5_DIR=${cryptominisat}/lib/cmake/cryptominisat5"
            "-Darjun_DIR=${arjun}/lib/cmake/arjun"
            "-DENABLE_TESTING=ON"
          ];
          doCheck = true;
          checkInputs = [ gtest ];
          buildInputs = [
            gmp
            mpfr
            zlib
            cryptominisat
            arjun
            sbva
            treedecomp
          ];
        };
    in
    {
      packages = forAllSystems (
        system:
        let
          approxmc = nixpkgsFor.${system}.callPackage approxmc-package {
            arjun = arjun.packages.${system}.arjun;
            cryptominisat = cryptominisat.packages.${system}.cryptominisat;
            sbva = sbva.packages.${system}.sbva;
            treedecomp = treedecomp.packages.${system}.treedecomp;
          };
        in
        {
          inherit approxmc;
          default = approxmc;
        }
      );
    };
}
