#include <catch2/catch_test_macros.hpp>

#include <cage_enum.hpp>
#include <seams_config.hpp>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <locale>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>

namespace {

const char *kKeys[] = {
    "SEAMS_CONFIG",  "SEAMS_FRAME",    "SEAMS_LAST",     "SEAMS_JOBS",
    "SEAMS_TYPE",    "SEAMS_CUTOFF",   "SEAMS_CAGE_EDGE", "SEAMS_K",       "SEAMS_GRAPH",
    "SEAMS_FAMILY",  "SEAMS_RESIDENT", "SEAMS_CELL",    "SEAMS_TPP",
    "SEAMS_BLOCK",   "SEAMS_OFFLOAD", "SEAMS_CARRY",   "LINKCELL_TPP",
    "LINKCELL_BLOCK",
    "YODA_FENNEL_PATH", "YODA_LUA_PATH"};

struct EnvGuard {
  std::vector<std::pair<std::string, std::string>> saved;
  std::vector<std::string> had;

  EnvGuard() {
    for (const char *k : kKeys) {
      if (const char *v = std::getenv(k)) {
        had.emplace_back(k);
        saved.emplace_back(k, v);
      }
      unsetenv(k);
    }
  }

  ~EnvGuard() {
    for (const char *k : kKeys) {
      unsetenv(k);
    }
    for (const auto &[k, v] : saved) {
      setenv(k.c_str(), v.c_str(), 1);
    }
  }
};

std::filesystem::path tmpEnv(const std::string &body) {
  auto p = std::filesystem::temp_directory_path() /
           ("seams-cfg-" + std::to_string(getpid()) + ".env");
  std::ofstream out(p);
  out << body;
  return p;
}

} // namespace

TEST_CASE("defaults when the environment is empty") {
  EnvGuard g;
  const auto cfg = seams::cfg::load();
  REQUIRE(cfg.frame == 1);
  REQUIRE(cfg.last == 0);
  REQUIRE(cfg.jobs == 1);
  REQUIRE(cfg.cutoff == 3.5);
  REQUIRE(cfg.cageEdge == "2.65,3.15");
  REQUIRE(cfg.k == 4);
  REQUIRE(cfg.graph == "seeded");
  REQUIRE(cfg.family == site::Family::waterIce);
  REQUIRE(cfg.resident == 0.80);
  REQUIRE(cfg.cell == 3.0);
  REQUIRE(cfg.tpp == 0);
  REQUIRE(cfg.block == 0);
  REQUIRE_FALSE(cfg.offload);
  REQUIRE(cfg.carry);
  REQUIRE(cfg.source.empty());
}

TEST_CASE("environment fills the runtime table") {
  EnvGuard g;
  setenv("SEAMS_K", "16", 1);
  setenv("SEAMS_CUTOFF", "3.25", 1);
  setenv("SEAMS_RESIDENT", "0.7", 1);
  setenv("LINKCELL_TPP", "4", 1);
  setenv("SEAMS_OFFLOAD", "1", 1);
  setenv("SEAMS_CARRY", "0", 1);
  const auto cfg = seams::cfg::load();
  REQUIRE(cfg.k == 16);
  REQUIRE(cfg.cutoff == 3.25);
  REQUIRE(cfg.resident == 0.7);
  REQUIRE(cfg.tpp == 4);
  REQUIRE(cfg.offload);
  REQUIRE_FALSE(cfg.carry);
}

TEST_CASE("file sets only unset keys") {
  EnvGuard g;
  const auto path = tmpEnv("SEAMS_K=8\nSEAMS_GRAPH=knn\n# comment\n");
  setenv("SEAMS_K", "16", 1);
  const auto cfg = seams::cfg::load(path.string());
  REQUIRE(cfg.k == 16);
  REQUIRE(cfg.graph == "knn");
  REQUIRE(cfg.source == path.string());
  std::filesystem::remove(path);
}

TEST_CASE("missing SEAMS_CONFIG is an error") {
  EnvGuard g;
  REQUIRE_THROWS_AS(seams::cfg::load("/no/such/seams.env"), std::runtime_error);
}

TEST_CASE("exportEnviron writes CLI values for getenv readers") {
  EnvGuard g;
  auto cfg = seams::cfg::load();
  cfg.tpp = 8;
  cfg.block = 256;
  cfg.cell = 3.0;
  seams::cfg::exportEnviron(cfg);
  REQUIRE(std::string(std::getenv("LINKCELL_TPP")) == "8");
  REQUIRE(std::string(std::getenv("LINKCELL_BLOCK")) == "256");
  REQUIRE(std::atof(std::getenv("SEAMS_CELL")) == 3.0);
}

TEST_CASE("exported numbers keep every digit in any global locale") {
  struct Comma : std::numpunct<char> {
    char do_decimal_point() const override { return ','; }
    char do_thousands_sep() const override { return '.'; }
    std::string do_grouping() const override { return "\3"; }
  };
  struct GlobalLocale {
    std::locale saved;
    explicit GlobalLocale(const std::locale &next)
        : saved(std::locale::global(next)) {}
    ~GlobalLocale() { std::locale::global(saved); }
  };
  EnvGuard g;
  auto cfg = seams::cfg::load();
  cfg.cutoff = 0.1;
  cfg.resident = 1.0 / 3.0;
  cfg.cell = 12345.5;
  {
    const GlobalLocale comma(std::locale(std::locale::classic(), new Comma));
    seams::cfg::exportEnviron(cfg);
  }
  REQUIRE(std::string(std::getenv("SEAMS_CUTOFF")) == "0.10000000000000001");
  REQUIRE(std::string(std::getenv("SEAMS_CELL")) == "12345.5");
  const auto back = seams::cfg::load();
  REQUIRE(back.cutoff == cfg.cutoff);
  REQUIRE(back.resident == cfg.resident);
  REQUIRE(back.cell == cfg.cell);
}

TEST_CASE("dump lists resolved keys") {
  EnvGuard g;
  setenv("SEAMS_JOBS", "4", 1);
  std::ostringstream os;
  seams::cfg::dump(seams::cfg::load(), os);
  const auto text = os.str();
  REQUIRE(text.find("SEAMS_JOBS=4") != std::string::npos);
  REQUIRE(text.find("SEAMS_GRAPH=seeded") != std::string::npos);
}

TEST_CASE("SEAMS_CAGE_EDGE fills the runtime table") {
  EnvGuard g;
  setenv("SEAMS_CAGE_EDGE", "None", 1);
  REQUIRE(seams::cfg::load().cageEdge == "none");
  setenv("SEAMS_CAGE_EDGE", "2.4,3.4", 1);
  const auto wide = cage::parseEdgeWindow(seams::cfg::load().cageEdge);
  REQUIRE(wide.enabled);
  REQUIRE(wide.lo == 2.4);
  REQUIRE(wide.hi == 3.4);
  setenv("SEAMS_CAGE_EDGE", "2.65-3.15", 1);
  REQUIRE_THROWS_AS(seams::cfg::load(), std::invalid_argument);
}

TEST_CASE("SEAMS_FAMILY fills the runtime table") {
  EnvGuard g;
  setenv("SEAMS_FAMILY", "ionicLiquid", 1);
  const auto cfg = seams::cfg::load();
  REQUIRE(cfg.family == site::Family::ionicLiquid);
  REQUIRE_FALSE(site::iceScoreAllowed(cfg.family));
}

TEST_CASE("parseFamily accepts camelCase and kebab aliases") {
  REQUIRE(site::parseFamily("waterIce") == site::Family::waterIce);
  REQUIRE(site::parseFamily("water-ice") == site::Family::waterIce);
  REQUIRE(site::parseFamily("ionicLiquid") == site::Family::ionicLiquid);
  REQUIRE(site::parseFamily("il") == site::Family::ionicLiquid);
  REQUIRE(site::parseFamily("moltenSalt") == site::Family::moltenSalt);
  REQUIRE(site::parseFamily("des") == site::Family::des);
  REQUIRE(site::parseFamily("electrolyte") == site::Family::electrolyte);
  REQUIRE(site::parseFamily("confinedIL") == site::Family::confinedIL);
  REQUIRE(site::parseFamily("confinedWater") == site::Family::confinedWater);
  REQUIRE(site::parseFamily("networkFormer") == site::Family::networkFormer);
  REQUIRE_THROWS_AS(site::parseFamily("not-a-family"), std::invalid_argument);
}

TEST_CASE("iceScoreAllowed is true only for waterIce") {
  REQUIRE(site::iceScoreAllowed(site::Family::waterIce));
  REQUIRE_FALSE(site::iceScoreAllowed(site::Family::ionicLiquid));
  REQUIRE_FALSE(site::iceScoreAllowed(site::Family::moltenSalt));
  REQUIRE_FALSE(site::iceScoreAllowed(site::Family::des));
  REQUIRE_FALSE(site::iceScoreAllowed(site::Family::electrolyte));
  REQUIRE_FALSE(site::iceScoreAllowed(site::Family::confinedIL));
  REQUIRE_FALSE(site::iceScoreAllowed(site::Family::confinedWater));
  REQUIRE_FALSE(site::iceScoreAllowed(site::Family::networkFormer));
}

TEST_CASE("refuseIceScore names the family") {
  const std::string il = site::refuseIceScore(site::Family::ionicLiquid);
  REQUIRE(il.find("ionicLiquid") != std::string::npos);
  const std::string salt = site::refuseIceScore(site::Family::moltenSalt);
  REQUIRE(salt.find("moltenSalt") != std::string::npos);
  const std::string el = site::refuseIceScore(site::Family::electrolyte);
  REQUIRE(el.find("electrolyte") != std::string::npos);
  REQUIRE(std::string(site::familyName(site::Family::waterIce)) == "waterIce");
}

TEST_CASE("pathFromArgv reads --config") {
  char a[] = "seams";
  char b[] = "--config";
  char c[] = "missing/x.env";
  char *argv[] = {a, b, c};
  REQUIRE(seams::cfg::pathFromArgv(3, argv) == "missing/x.env");
  char d[] = "--config=missing/y.env";
  char *argv2[] = {a, d};
  REQUIRE(seams::cfg::pathFromArgv(2, argv2) == "missing/y.env");
}
