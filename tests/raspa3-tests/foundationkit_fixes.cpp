#include <H5Cpp.h>
#include <gtest/gtest.h>
#define CL_TARGET_OPENCL_VERSION 120
#ifdef __APPLE__
#include <OpenCL/cl.h>
#elif _WIN32
#include <CL/cl.h>
#else
#include <CL/opencl.h>
#endif

#if !defined(_WIN32)
#include <signal.h>
#include <sys/resource.h>
#endif

#include "../test_support.hpp"

import std;

import archive;
import characterset;
import getopt;
import indexpath;
import scanner;
import stringutils;
import threadpool;
import hdf5;
import opencl;
import units;
import json;

// A number is the whole token: '3.5' is no integer and '2x' no number (the library parsers stopped at the first
// character they could not read and gave 3 and 2), and a refused token stays to be scanned as something else.
TEST(FOUNDATIONKIT_FIXES, scanner_takes_a_number_from_the_whole_token_only)
{
  Scanner scanner("3.5 2x", CharacterSet::whitespaceAndNewlineCharacterSet());
  int n = -1;
  double x = -1.0;
  EXPECT_FALSE(scanner.scanInt(n));
  EXPECT_EQ(n, -1);
  EXPECT_TRUE(scanner.scanDouble(x));  // the refused token is still there
  EXPECT_DOUBLE_EQ(x, 3.5);
  EXPECT_FALSE(scanner.scanDouble(x));
  EXPECT_DOUBLE_EQ(x, 3.5);
  std::string token;
  EXPECT_TRUE(scanner.scanUpToCharacters(CharacterSet::whitespaceAndNewlineCharacterSet(), token));
  EXPECT_EQ(token, "2x");
}

TEST(FOUNDATIONKIT_FIXES, scanner_reads_numbers_and_the_last_token_and_line)
{
  Scanner numbers("1.5 -7 2.25", CharacterSet::whitespaceAndNewlineCharacterSet());
  double x{};
  int n{};
  EXPECT_TRUE(numbers.scanDouble(x));
  EXPECT_DOUBLE_EQ(x, 1.5);
  EXPECT_TRUE(numbers.scanInt(n));
  EXPECT_EQ(n, -7);
  // the last token has no delimiter after it
  EXPECT_TRUE(numbers.scanDouble(x));
  EXPECT_DOUBLE_EQ(x, 2.25);
  EXPECT_FALSE(numbers.scanDouble(x));
  EXPECT_FALSE(Scanner("abc", CharacterSet::whitespaceAndNewlineCharacterSet()).scanDouble(x));

  Scanner tokens("alpha\tbeta", CharacterSet::whitespaceAndNewlineCharacterSet());
  std::string token;
  EXPECT_TRUE(tokens.scanUpToCharacters(CharacterSet::whitespaceAndNewlineCharacterSet(), token));
  EXPECT_EQ(token, "alpha");  // the tab is whitespace
  EXPECT_TRUE(tokens.scanUpToCharacters(CharacterSet::whitespaceAndNewlineCharacterSet(), token));
  EXPECT_EQ(token, "beta");
  EXPECT_TRUE(tokens.isAtEnd());

  Scanner lines("first\nlast", CharacterSet::whitespaceCharacterSet());
  std::string line;
  EXPECT_TRUE(lines.scanLine(line));
  EXPECT_EQ(line, "first");
  EXPECT_TRUE(lines.scanLine(line));
  EXPECT_EQ(line, "last");
  EXPECT_FALSE(lines.scanLine(line));
}

TEST(FOUNDATIONKIT_FIXES, whitespace_and_newline_set_holds_the_tab)
{
  const std::string set = CharacterSet::whitespaceAndNewlineCharacterSet().string();
  EXPECT_TRUE(set.contains('\t'));
  EXPECT_TRUE(set.contains(' '));
  EXPECT_TRUE(set.contains('\n'));
}

TEST(FOUNDATIONKIT_FIXES, equal_index_paths_compare_equal)
{
  EXPECT_TRUE(IndexPath(3) == IndexPath(3));
  EXPECT_FALSE(IndexPath(3) == IndexPath(4));
}

TEST(FOUNDATIONKIT_FIXES, an_optional_argument_takes_the_next_value_but_not_the_next_option)
{
  std::array<std::string, 5> storage{"raspa3", "-o", "value", "-o", "-v"};
  std::array<char*, 5> argv{};
  for (std::size_t i = 0; i < storage.size(); ++i) argv[i] = storage[i].data();

  std::vector<std::string> optionalValues;
  bool verbose = false;
  argparser::argparser parser(static_cast<int>(argv.size()), argv.data());
  parser.reg({"-o"}, "value", argparser::argparser::optional_argument, "",
             [&](const std::string& value) { optionalValues.push_back(value); });
  parser.reg({"-v"}, argparser::argparser::no_argument, "", [&](const std::string&) { verbose = true; });
  parser();

  ASSERT_EQ(optionalValues.size(), 2uz);
  EXPECT_EQ(optionalValues[0], "value");
  EXPECT_EQ(optionalValues[1], "");
  EXPECT_TRUE(verbose);
}

TEST(FOUNDATIONKIT_FIXES, trim_handles_empty_and_blank_strings)
{
  EXPECT_EQ(trim(""), "");
  EXPECT_EQ(trim("   "), "");
  EXPECT_EQ(trim("  a b \t"), "a b");
}

TEST(FOUNDATIONKIT_FIXES, reading_a_map_replaces_its_contents)
{
  TemporaryDirectory workspace;
  const std::filesystem::path file = workspace.path() / "map.bin";
  {
    std::ofstream stream(file, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << std::map<int, double>{{1, 1.5}};
    archive << std::unordered_map<int, double>{{2, 2.5}};
  }
  std::map<int, double> map{{7, 7.0}};
  std::unordered_map<int, double> unorderedMap{{8, 8.0}};
  {
    std::ifstream stream(file, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> map;
    archive >> unorderedMap;
  }
  EXPECT_EQ(map, (std::map<int, double>{{1, 1.5}}));
  EXPECT_EQ(unorderedMap, (std::unordered_map<int, double>{{2, 2.5}}));
}

TEST(FOUNDATIONKIT_FIXES, acceleration_unit_is_length_per_time_squared)
{
  // the acceleration factor and strings carried the diffusion unit m^2/s
  Units::setUnits(Units::System::RASPA);
  EXPECT_DOUBLE_EQ(Units::AccelerationConversionFactor, Units::LengthUnit / (Units::TimeUnit * Units::TimeUnit));
  EXPECT_DOUBLE_EQ(Units::DiffusionConversionFactor, Units::LengthUnit * Units::LengthUnit / Units::TimeUnit);
  EXPECT_EQ(Units::unitOfAccelerationString, "m.s⁻²");
  EXPECT_EQ(Units::unitOfDiffusionString, "m².s⁻¹");

  const nlohmann::json status = Units::jsonStatus();
  EXPECT_TRUE(status.contains("acceleration [m/s²]"));
  EXPECT_FALSE(status.contains("acceleration [m²/s]"));
  EXPECT_DOUBLE_EQ(status["acceleration [m/s²]"].get<double>(), Units::AccelerationConversionFactor);
}

TEST(FOUNDATIONKIT_FIXES, reduced_units_set_the_diffusion_and_energy_per_mol_strings)
{
  Units::setUnits(Units::System::ReducedUnits);
  EXPECT_EQ(Units::unitOfDiffusionString, "σ².𝜏⁻¹");
  EXPECT_EQ(Units::unitOfAccelerationString, "ε.σ⁻¹.m⁻¹");
  // used to keep the SI string of the previous unit system
  EXPECT_NE(Units::unitOfEnergyPerMolString, "J.mol⁻¹");
  EXPECT_EQ(Units::unitOfEnergyPerMolString, Units::unitOfEnthalpyPerMolString);

  Units::setUnits(Units::System::RASPA);
  EXPECT_EQ(Units::unitOfEnergyPerMolString, "J.mol⁻¹");
  EXPECT_EQ(Units::unitOfAccelerationString, "m.s⁻²");
}

TEST(FOUNDATIONKIT_FIXES, serial_thread_pool_runs_enqueued_tasks_inline)
{
  // one thread requested: no worker; the task used to be dropped and the future threw broken_promise
  auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance();
  pool.init(1, ThreadPool::ThreadingType::ThreadPool);
  EXPECT_EQ(pool.getThreadingType(), ThreadPool::ThreadingType::Serial);
  EXPECT_EQ(pool.getThreadCount(), 0uz);

  std::future<int> future = pool.enqueue([](int a, int b) { return a * b; }, 6, 7);
  EXPECT_EQ(future.get(), 42);

  std::atomic<int> counter{0};
  pool.enqueue_detach([&counter] { counter.fetch_add(1); });
  pool.wait_for_tasks();
  EXPECT_EQ(counter.load(), 1);

  std::future<void> failing = pool.enqueue([] { throw std::runtime_error("inside the task"); });
  EXPECT_THROW(failing.get(), std::runtime_error);
}

TEST(FOUNDATIONKIT_FIXES, thread_pool_completes_tasks_queued_faster_than_its_workers_wake)
{
  // many tasks land on a worker before it wakes: the signal used to be a binary semaphore released past its
  // single permit
  auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance();
  pool.init(3, ThreadPool::ThreadingType::ThreadPool);
  ASSERT_EQ(pool.getThreadingType(), ThreadPool::ThreadingType::ThreadPool);
  // two workers (the calling thread is the third)
  const std::size_t workers = pool.getThreadCount();
  ASSERT_EQ(workers, 2uz);

  std::vector<std::future<std::size_t>> futures;
  for (std::size_t i = 0; i < 2000; ++i) futures.push_back(pool.enqueue([i] { return i * i; }));
  pool.wait_for_tasks();
  for (std::size_t i = 0; i < futures.size(); ++i) EXPECT_EQ(futures[i].get(), i * i);

  // asking for one thread afterwards switches to serial work, even though the workers stay alive
  pool.init(1, ThreadPool::ThreadingType::ThreadPool);
  EXPECT_EQ(pool.getThreadingType(), ThreadPool::ThreadingType::Serial);
  EXPECT_EQ(pool.getThreadCount(), 0uz);
  EXPECT_EQ(pool.enqueue([] { return 5; }).get(), 5);

  pool.init(3, ThreadPool::ThreadingType::ThreadPool);
  EXPECT_EQ(pool.getThreadingType(), ThreadPool::ThreadingType::ThreadPool);
  EXPECT_EQ(pool.getThreadCount(), workers);
}

TEST(FOUNDATIONKIT_FIXES, archive_chains_optional_and_variant_and_rejects_a_bad_variant_index)
{
  TemporaryDirectory workspace;
  const std::filesystem::path file = workspace.path() / "chain.bin";
  {
    // the optional and variant insertions returned a const archive, which ended the chain
    std::ofstream stream(file, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << std::optional<int>{3} << std::variant<int, double>{2.5} << std::optional<int>{} << 7;
    archive << std::size_t{2};  // not a valid variant index
  }
  std::ifstream stream(file, std::ios::binary);
  Archive<std::ifstream> archive(stream);
  std::optional<int> first, third;
  std::variant<int, double> second;
  int fourth = 0;
  archive >> first >> second >> third >> fourth;
  EXPECT_EQ(first, std::optional<int>{3});
  EXPECT_EQ(second, (std::variant<int, double>{2.5}));
  EXPECT_FALSE(third.has_value());
  EXPECT_EQ(fourth, 7);
  std::variant<int, double> bad{1};
  EXPECT_THROW(archive >> bad, std::runtime_error);
}

TEST(FOUNDATIONKIT_FIXES, a_restart_file_shorter_than_its_header_is_reported_as_truncated)
{
  TemporaryDirectory workspace;
  const std::filesystem::path file = workspace.path() / "restart_data.bin";
  {
    std::ofstream stream(file, std::ios::binary);
    const std::uint32_t marker = 0x01020304;
    stream.write(reinterpret_cast<const char*>(&marker), sizeof(marker));
    stream.write("abcdef", 6);  // 10 bytes: past the marker but short of the 20-byte header
  }
  int object = 0;
  try
  {
    readBinaryRestartFile(object, file.string());
    FAIL() << "a 10-byte restart file was accepted";
  }
  catch (const std::runtime_error& error)
  {
    const std::string message = error.what();
    EXPECT_NE(message.find(file.string()), std::string::npos) << message;
    EXPECT_NE(message.find("truncated"), std::string::npos) << message;
  }
}

// The integer types by width and signedness: std::uint64_t (unsigned long long on macOS, not the unsigned long of
// std::size_t) and std::int64_t were refused as unsupported.
TEST(FOUNDATIONKIT_FIXES, hdf5_writer_takes_fixed_width_integers)
{
  TemporaryDirectory workspace;
  const std::filesystem::path file = workspace.path() / "integers.h5";
  {
    HDF5Writer writer(file.string());
    writer.createGroup("/g");
    writer.createDataset<std::uint64_t>("/g", "u", {2}, {});
    writer.createDataset<std::int64_t>("/g", "s", {2}, {});
    writer.writeVector<std::uint64_t>("/g", "u", std::vector<std::uint64_t>{1, 18446744073709551615ull});
    writer.writeVector<std::int64_t>("/g", "s", std::vector<std::int64_t>{-3, 9223372036854775807ll});
  }
  H5::H5File reader(file.string(), H5F_ACC_RDONLY);
  std::vector<std::uint64_t> u(2);
  reader.openDataSet("/g/u").read(u.data(), H5::PredType::NATIVE_UINT64);
  EXPECT_EQ(u, (std::vector<std::uint64_t>{1, 18446744073709551615ull}));
  std::vector<std::int64_t> s(2);
  reader.openDataSet("/g/s").read(s.data(), H5::PredType::NATIVE_INT64);
  EXPECT_EQ(s, (std::vector<std::int64_t>{-3, 9223372036854775807ll}));
}

TEST(FOUNDATIONKIT_FIXES, hdf5_writer_refuses_short_buffers_and_writes_bools_as_hbool)
{
  TemporaryDirectory workspace;
  const std::filesystem::path file = workspace.path() / "data.h5";
  {
    HDF5Writer writer(file.string());
    writer.createGroup("/g");
    writer.createDataset<double>("/g", "d", {3}, {});
    writer.createDataset<bool>("/g", "b", {3}, {});
    writer.createDataset<int>("/g", "m", {2, 2}, {});

    // a whole-dataset write reads as many elements as the dataset holds: a shorter vector was read past its end
    EXPECT_THROW(writer.writeVector<double>("/g", "d", std::vector<double>{1.0, 2.0}), std::invalid_argument);
    EXPECT_THROW(writer.writeVector<bool>("/g", "b", std::vector<bool>{true}), std::invalid_argument);
    writer.writeVector<double>("/g", "d", std::vector<double>{1.0, 2.0, 3.0});
    writer.writeVector<bool>("/g", "b", std::vector<bool>{true, false, true});

    // one coordinate per dimension: fewer indices were read past the end of the index vector
    EXPECT_THROW(writer.writeSingleValue<int>("/g", "m", std::vector<hsize_t>{1}, 5), std::invalid_argument);
    EXPECT_THROW(writer.writeSingleValue<int>("/g", "m", std::vector<hsize_t>{}, 5), std::invalid_argument);
    writer.writeSingleValue<int>("/g", "m", std::vector<hsize_t>{1, 0}, 5);
  }

  H5::H5File reader(file.string(), H5F_ACC_RDONLY);
  std::vector<double> d(3);
  reader.openDataSet("/g/d").read(d.data(), H5::PredType::NATIVE_DOUBLE);
  EXPECT_EQ(d, (std::vector<double>{1.0, 2.0, 3.0}));
  hbool_t b[3] = {false, false, false};
  reader.openDataSet("/g/b").read(b, H5::PredType::NATIVE_HBOOL);
  EXPECT_TRUE(b[0]);
  EXPECT_FALSE(b[1]);
  EXPECT_TRUE(b[2]);
  std::vector<int> m(4);
  reader.openDataSet("/g/m").read(m.data(), H5::PredType::NATIVE_INT);
  EXPECT_EQ(m, (std::vector<int>{0, 0, 5, 0}));
}

TEST(FOUNDATIONKIT_FIXES, opencl_device_queries_tolerate_absent_devices)
{
  // the counts start at zero and the errors are checked, so a device type that no platform offers (or no
  // platform at all) yields no device instead of sizing a vector from an uninitialized count
  EXPECT_FALSE(OpenCL::bestOpenCLDevice(CL_DEVICE_TYPE_ACCELERATOR).has_value());

  // the status report prints zero-initialized work-item and image sizes when a query is not answered
  OpenCL::initialize();
  const std::string status = OpenCL::printBestOpenCLDevice();
  EXPECT_FALSE(status.empty());
}

TEST(FOUNDATIONKIT_FIXES, simplified_trims_and_collapses_whitespace)
{
  // it used to return its argument unchanged
  EXPECT_EQ(simplified("  P 21/c   "), "P 21/c");
  EXPECT_EQ(simplified("\tF\n m  -3   m\t"), "F m -3 m");
  EXPECT_EQ(simplified("   "), "");
  EXPECT_EQ(simplified(""), "");
  EXPECT_EQ(simplified("single"), "single");
}

TEST(FOUNDATIONKIT_FIXES, case_insensitive_compare_accepts_bytes_above_ascii)
{
  // bytes above 0x7f are negative as char and were passed to std::tolower as such
  const std::string angstrom = "\xC3\x85ngstr\xC3\xB6m";
  EXPECT_TRUE(caseInSensStringCompare(angstrom, angstrom));
  EXPECT_TRUE(caseInSensStringCompare("\xC3\x85NGSTR\xC3\xB6M", angstrom));
  EXPECT_FALSE(caseInSensStringCompare("\xC3\x85ngstr\xC3\xB6m", "\xC3\x85ngstr\xC3\xB6n"));
  EXPECT_TRUE(caseInSensStringCompare("Methane", "mEtHaNe"));
  EXPECT_FALSE(caseInSensStringCompare("Methane", "Methan"));
}

TEST(FOUNDATIONKIT_FIXES, read_file_content_rejects_a_directory)
{
  TemporaryDirectory workspace;
  const std::filesystem::path file = workspace.path() / "content.txt";
  {
    std::ofstream stream(file);
    stream << "hello\n";
  }
  EXPECT_EQ(readFileContent(file.string(), ""), "hello\n");
  EXPECT_EQ(readFileContent((workspace.path() / "content").string(), ".txt"), "hello\n");
  // a directory exists, and reading it as a stream used to return an empty string silently
  EXPECT_THROW(readFileContent(workspace.path().string(), ""), std::runtime_error);
  EXPECT_THROW(readFileContent((workspace.path() / "missing").string(), ".txt"), std::runtime_error);
}

TEST(FOUNDATIONKIT_FIXES, index_path_decrement_stops_at_zero_and_const_paths_compose)
{
  IndexPath path(0);
  path.decreaseValueAtLastIndex();  // used to wrap to the largest std::size_t
  EXPECT_EQ(path.lastIndex(), 0uz);
  IndexPath two(2);
  two.decreaseValueAtLastIndex();
  EXPECT_EQ(two.lastIndex(), 1uz);

  // size, appending and + are usable on a const path
  const IndexPath base = IndexPath(1).appending(2);
  EXPECT_EQ(base.size(), 2uz);
  EXPECT_EQ(base.appending(3).size(), 3uz);
  EXPECT_EQ((base + IndexPath(7)).lastIndex(), 7uz);
}

TEST(FOUNDATIONKIT_FIXES, argparser_tolerates_a_negative_count_and_shows_help_from_the_parsed_instance)
{
  // a negative argc wrapped into a huge reservation
  argparser::argparser empty(-1, nullptr);
  EXPECT_TRUE(empty());

  std::array<std::string, 2> storage{"raspa3", "--help"};
  std::array<char*, 2> argv{};
  for (std::size_t i = 0; i < storage.size(); ++i) argv[i] = storage[i].data();
  argparser::argparser parser(static_cast<int>(argv.size()), argv.data());
  parser.info("test", "raspa3").help({"-h", "--help"}, "show this help");
  // the help option no longer binds the address of the registering instance: a copy works as well
  argparser::argparser copy = parser;
  testing::internal::CaptureStdout();
  EXPECT_THROW(copy(), argparser::help_requested_exception);
  const std::string shown = testing::internal::GetCapturedStdout();
  EXPECT_NE(shown.find("Usage:"), std::string::npos);
}

// Not on Windows, which has no file-size limit to simulate it with.
#if !defined(_WIN32)
// A restart checkpoint that runs out of space mid-payload (simulated with a file-size limit, which fails the write
// with EFBIG like ENOSPC or a quota) is dropped: the stream buffer swap after the payload cleared the failure, so
// the truncated payload was sealed with a valid checksum and renamed over the latest checkpoint, and the next
// checkpoint rotated it over the previous one as well.
TEST(FOUNDATIONKIT_FIXES, restart_checkpoint_that_runs_out_of_space_keeps_both_previous_checkpoints)
{
  TemporaryDirectory directory;
  const std::string fileName = (directory.path() / "restart_data.bin").string();
  auto payload = [](double value) { return std::vector<double>(1uz << 18uz, value); };  // 2 MiB
  auto contents = [](const std::string& name)
  {
    std::ifstream stream(name, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(stream), {});
  };

  writeBinaryRestartFile(payload(1.0), fileName);
  writeBinaryRestartFile(payload(2.0), fileName);
  const std::string latest = contents(fileName);
  const std::string previous = contents(fileName + ".prev");
  ASSERT_GT(latest.size(), 1uz << 21uz);
  ASSERT_GT(previous.size(), 1uz << 21uz);

  {
    rlimit original{};
    ASSERT_EQ(::getrlimit(RLIMIT_FSIZE, &original), 0);
    rlimit limited = original;
    limited.rlim_cur = 1u << 20u;
    // the limit signals SIGXFSZ on the write past it; ignored, the write fails with EFBIG instead
    auto* const originalHandler = ::signal(SIGXFSZ, SIG_IGN);
    ASSERT_EQ(::setrlimit(RLIMIT_FSIZE, &limited), 0);
    writeBinaryRestartFile(payload(3.0), fileName);
    ::setrlimit(RLIMIT_FSIZE, &original);
    ::signal(SIGXFSZ, originalHandler);
  }

  EXPECT_TRUE(contents(fileName) == latest) << "the latest checkpoint was replaced";
  EXPECT_TRUE(contents(fileName + ".prev") == previous) << "the previous checkpoint was replaced";
  EXPECT_FALSE(std::filesystem::exists(fileName + "_temp"));

  std::vector<double> restored;
  readBinaryRestartFile(restored, fileName);
  EXPECT_TRUE(restored == payload(2.0));
}

#endif

// A pool switched to serial after its workers started keeps them alive, but runs every task on the calling thread:
// the dispatch used to hand tasks to the workers whatever the threading type.
TEST(FOUNDATIONKIT_FIXES, a_pool_switched_to_serial_runs_tasks_on_the_calling_thread)
{
  auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance();
  pool.init(3, ThreadPool::ThreadingType::ThreadPool);
  ASSERT_EQ(pool.getThreadCount(), 2uz);

  pool.init(3, ThreadPool::ThreadingType::Serial);
  ASSERT_EQ(pool.getThreadingType(), ThreadPool::ThreadingType::Serial);
  const std::thread::id caller = std::this_thread::get_id();
  for (std::size_t i = 0; i < 64; ++i)
  {
    EXPECT_EQ(pool.enqueue([] { return std::this_thread::get_id(); }).get(), caller);
  }

  pool.init(3, ThreadPool::ThreadingType::ThreadPool);
  EXPECT_EQ(pool.getThreadingType(), ThreadPool::ThreadingType::ThreadPool);
}

// No character of the set at the scan location is no match, as for the other scans (it was true with an empty
// string, so a loop over tokens never ended).
TEST(FOUNDATIONKIT_FIXES, scanning_characters_without_a_match_is_false)
{
  Scanner scanner("abc def", CharacterSet::newlineCharacterSet());
  std::string into = "unchanged";
  EXPECT_FALSE(scanner.scanCharacters(CharacterSet::whitespaceCharacterSet(), into));
  EXPECT_TRUE(into.empty());
  EXPECT_TRUE(scanner.scanUpToCharacters(CharacterSet::whitespaceCharacterSet(), into));
  EXPECT_EQ(into, "abc");
  EXPECT_TRUE(scanner.scanCharacters(CharacterSet::whitespaceCharacterSet(), into));
  EXPECT_EQ(into, " ");
}

// A single bool is written through an hbool_t, the size of the memory type, and reads back as written.
TEST(FOUNDATIONKIT_FIXES, hdf5_writer_writes_a_single_bool_as_hbool)
{
  TemporaryDirectory workspace;
  const std::filesystem::path file = workspace.path() / "single.h5";
  {
    HDF5Writer writer(file.string());
    writer.createGroup("/g");
    writer.createDataset<bool>("/g", "b", {3}, {});
    writer.writeVector<bool>("/g", "b", std::vector<bool>{false, false, false});
    writer.writeSingleValue<bool>("/g", "b", std::vector<hsize_t>{1}, true);
  }
  H5::H5File reader(file.string(), H5F_ACC_RDONLY);
  hbool_t b[3] = {true, false, true};
  reader.openDataSet("/g/b").read(b, H5::PredType::NATIVE_HBOOL);
  EXPECT_FALSE(b[0]);
  EXPECT_TRUE(b[1]);
  EXPECT_FALSE(b[2]);
}

// A misspelled switch is not a positional argument: '--orientation' (for '--orientations') was taken for the input
// file name when the positional slot was still free, and the switch meant was silently missing. A negative number or
// a plain file name is still a positional argument.
TEST(FOUNDATIONKIT_FIXES, argparser_refuses_an_unknown_switch_instead_of_taking_it_for_a_file)
{
  for (const std::string unknown : {"--orientation", "-x"})
  {
    std::array<std::string, 2> storage{"raspa3", unknown};
    std::array<char*, 2> argv{};
    for (std::size_t i = 0; i < storage.size(); ++i) argv[i] = storage[i].data();
    std::string file;
    argparser::argparser parser(static_cast<int>(argv.size()), argv.data());
    parser.pos("FILE", "the input", [&](const std::string& value) { file = value; });
    EXPECT_THROW(parser(), argparser::unknown_option_exception) << unknown;
    EXPECT_TRUE(file.empty());
  }
  for (const std::string positional : {"my structure.cif", "-5"})
  {
    std::array<std::string, 2> storage{"raspa3", positional};
    std::array<char*, 2> argv{};
    for (std::size_t i = 0; i < storage.size(); ++i) argv[i] = storage[i].data();
    std::string file;
    argparser::argparser parser(static_cast<int>(argv.size()), argv.data());
    parser.pos("FILE", "the input", [&](const std::string& value) { file = value; });
    EXPECT_NO_THROW(parser());
    EXPECT_EQ(file, positional);
  }
}

// The character sets are matched byte by byte on UTF-8 text: the 0x85 of 'Å' (0xC3 0x85) and the 0xA0 of a
// non-breaking space (0xC2 0xA0) are continuation bytes, not a line end or a space.
TEST(FOUNDATIONKIT_FIXES, character_sets_do_not_split_utf8_characters)
{
  const std::string text = "10.0 0.0 0.0 # a in \xC3\x85ngstrom,\xC2\xA0ok\nnext";
  Scanner scanner(text, CharacterSet::whitespaceCharacterSet());
  std::string line;
  EXPECT_TRUE(scanner.scanUpToCharacters(CharacterSet::newlineCharacterSet(), line));
  EXPECT_EQ(line, "10.0 0.0 0.0 # a in \xC3\x85ngstrom,\xC2\xA0ok");

  Scanner words("\xC3\x85ngstrom\xC2\xA0unit", CharacterSet::newlineCharacterSet());
  std::string word;
  EXPECT_TRUE(words.scanUpToCharacters(CharacterSet::whitespaceAndNewlineCharacterSet(), word));
  EXPECT_EQ(word, "\xC3\x85ngstrom\xC2\xA0unit");
}

// A pool of one worker: a task that waits for work it enqueues (a nested parallel loop) waited for itself, since the
// work queued behind it on the only worker; it now runs on the same thread. A task that waits for all tasks waits for
// itself, and is refused. And another number of threads asked for later restarts the workers (it was ignored).
TEST(FOUNDATIONKIT_FIXES, thread_pool_runs_nested_work_and_follows_a_new_number_of_threads)
{
  auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance();
  pool.init(2, ThreadPool::ThreadingType::ThreadPool);
  ASSERT_EQ(pool.getThreadingType(), ThreadPool::ThreadingType::ThreadPool);
  ASSERT_EQ(pool.getThreadCount(), 1uz);

  std::future<int> outer = pool.enqueue([&pool] { return pool.enqueue([] { return 7; }).get() + 1; });
  ASSERT_EQ(outer.wait_for(std::chrono::seconds(10)), std::future_status::ready);
  EXPECT_EQ(outer.get(), 8);

  std::future<void> waiting = pool.enqueue([&pool] { pool.wait_for_tasks(); });
  ASSERT_EQ(waiting.wait_for(std::chrono::seconds(10)), std::future_status::ready);
  EXPECT_THROW(waiting.get(), std::logic_error);

  pool.init(3, ThreadPool::ThreadingType::ThreadPool);
  EXPECT_EQ(pool.getThreadCount(), 2uz);
  std::vector<std::future<std::size_t>> futures;
  for (std::size_t i = 0; i < 200; ++i) futures.push_back(pool.enqueue([i] { return i + 1; }));
  for (std::size_t i = 0; i < futures.size(); ++i) EXPECT_EQ(futures[i].get(), i + 1);
}

// A length in an archive is checked against the rest of the file before anything is allocated for it: a corrupted
// length made the vector and string reads allocate whatever it said (and overflow the size of the read).
TEST(FOUNDATIONKIT_FIXES, archive_refuses_a_length_longer_than_the_file)
{
  TemporaryDirectory workspace;
  const std::filesystem::path file = workspace.path() / "lengths.bin";
  {
    std::ofstream stream(file, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << std::size_t{1} << std::uint64_t{0} << std::numeric_limits<std::size_t>::max() / 2;
  }
  std::ifstream stream(file, std::ios::binary);
  Archive<std::ifstream> archive(stream);
  std::vector<double> fits;
  archive >> fits;
  EXPECT_EQ(fits.size(), 1uz);
  std::string huge;
  EXPECT_THROW(archive >> huge, std::runtime_error);
}

// A scan up to a set that stands on a character of the set scans nothing, which is no match: it reported one, and a
// loop over the tokens stood still.
TEST(FOUNDATIONKIT_FIXES, scanning_up_to_characters_without_scanning_any_is_false)
{
  Scanner scanner(",abc", CharacterSet::whitespaceCharacterSet());
  std::string into = "unchanged";
  EXPECT_FALSE(scanner.scanUpToCharacters(CharacterSet(","), into));
  EXPECT_TRUE(into.empty());
}

// An empty dataset takes an empty vector (whose buffer may be null), and a string dataset of strings that are all
// empty a length of zero: both were refused by HDF5.
TEST(FOUNDATIONKIT_FIXES, hdf5_writer_writes_empty_vectors_and_empty_strings)
{
  TemporaryDirectory workspace;
  const std::filesystem::path file = workspace.path() / "empty.h5";
  HDF5Writer writer(file.string());
  writer.createGroup("/g");
  writer.createDataset<double>("/g", "d", {0}, {});
  EXPECT_NO_THROW(writer.writeVector<double>("/g", "d", std::vector<double>{}));
  EXPECT_NO_THROW(writer.createStringDataset("/g", "s", {1}, 0));
  EXPECT_NO_THROW(writer.writeVector<std::string>("/g", "s", std::vector<std::string>{""}));
}

namespace
{
// An object that fails half-way through its serialization.
struct FailingPayload
{
};
Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const FailingPayload&)
{
  archive << std::vector<double>(4096uz, 1.0);
  throw std::runtime_error("the object cannot be written");
}
}  // namespace

// A checkpoint that cannot be written leaves the two that are there and nothing else: a file that could not be
// opened was serialized into a buffer without a file all the same, and a serialization that threw left the
// temporary file behind, and the stream with the address of a buffer that was gone.
TEST(FOUNDATIONKIT_FIXES, restart_checkpoint_that_cannot_be_written_leaves_the_previous_ones)
{
  TemporaryDirectory directory;
  const std::string fileName = (directory.path() / "restart_data.bin").string();
  auto contents = [](const std::string& name)
  {
    std::ifstream stream(name, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(stream), {});
  };
  writeBinaryRestartFile(std::vector<double>(64uz, 1.0), fileName);
  writeBinaryRestartFile(std::vector<double>(64uz, 2.0), fileName);
  const std::string latest = contents(fileName);
  const std::string previous = contents(fileName + ".prev");
  ASSERT_FALSE(latest.empty());
  ASSERT_FALSE(previous.empty());

  EXPECT_NO_THROW(writeBinaryRestartFile(FailingPayload{}, fileName));
  EXPECT_FALSE(std::filesystem::exists(fileName + "_temp"));
  EXPECT_TRUE(contents(fileName) == latest);
  EXPECT_TRUE(contents(fileName + ".prev") == previous);

  // a directory that does not exist: nothing is written, and nothing is made
  const std::filesystem::path missing = directory.path() / "missing";
  EXPECT_NO_THROW(writeBinaryRestartFile(std::vector<double>(64uz, 3.0), (missing / "restart_data.bin").string()));
  EXPECT_FALSE(std::filesystem::exists(missing));

  std::vector<double> restored;
  readBinaryRestartFile(restored, fileName);
  EXPECT_TRUE(restored == std::vector<double>(64uz, 2.0));
}

// The units of the status output are those of the unit system: in reduced units the keys named metres, Joule and
// Kelvin for conversion factors that are all one. The polarizability has a unit in the SI, and the Boltzmann
// constant takes a temperature to an energy, not the other way round.
TEST(FOUNDATIONKIT_FIXES, the_status_of_the_units_names_the_units_of_the_unit_system)
{
  Units::setUnits(Units::System::ReducedUnits);
  const nlohmann::json reduced = Units::jsonStatus();
  const std::string reducedText = Units::printStatus();
  Units::setUnits(Units::System::RASPA);
  const nlohmann::json physical = Units::jsonStatus();
  const std::string physicalText = Units::printStatus();

  EXPECT_EQ(reduced["unit system"], "reduced");
  EXPECT_EQ(reduced["temperature"], "reduced");
  EXPECT_TRUE(reduced.contains("length [reduced]"));
  EXPECT_TRUE(reduced.contains("energy [reduced]"));
  EXPECT_TRUE(reduced.contains("pressure [reduced]"));
  for (const auto& [key, value] : reduced.items())
  {
    for (const std::string_view unit : {"[m]", "[s]", "[kg]", "[J]", "[N]", "[Pa]", "[K]", "[V]", "[m/s]"})
      EXPECT_FALSE(key.ends_with(unit)) << key;
  }
  EXPECT_FALSE(reducedText.contains("Kelvin")) << reducedText;

  EXPECT_EQ(physical["unit system"], "RASPA");
  EXPECT_EQ(physical["temperature"], "Kelvin");
  // (the keys of a run in physical units are the ones they were, except for the polarizability)
  for (const char* key : {"length [m]", "time [s]", "mass [kg]", "energy [J]", "pressure [Pa]", "electric field [V/m]",
                          "Coulomb potential [K]", "Energy to Kelvin [-]", "Kelvin to energy [-]"})
    EXPECT_TRUE(physical.contains(key)) << key;
  EXPECT_FALSE(physical.contains("polarizability [-]"));
  EXPECT_TRUE(physical.contains("polarizability [C².m²/J]"));
  EXPECT_TRUE(physicalText.contains("conversion from temperature (in Kelvin) to energy")) << physicalText;
  // (in the text as in the keys: the line of the polarizability ended in "[-]")
  const auto polarizabilityLine = [](const std::string& text)
  {
    const std::size_t begin = text.find("Unit of polarizability");
    return begin == std::string::npos ? std::string() : text.substr(begin, text.find('\n', begin) - begin);
  };
  EXPECT_TRUE(polarizabilityLine(physicalText).ends_with("[C².m².J⁻¹]")) << polarizabilityLine(physicalText);
  EXPECT_TRUE(polarizabilityLine(reducedText).ends_with("[q².σ².ε⁻¹]")) << polarizabilityLine(reducedText);
}

// A task is called through std::invoke, which is what its constraint asks for: a pointer to a member function with
// its object met the constraint and did not compile, and neither did a function whose call operator is not const
// on a library without std::move_only_function.
TEST(FOUNDATIONKIT_FIXES, the_pool_takes_member_functions_and_functions_that_change_their_state)
{
  auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance();
  pool.init(3, ThreadPool::ThreadingType::Serial);
  struct Counter
  {
    int value{0};
    int add(int amount)
    {
      value += amount;
      return value;
    }
    void reset() { value = 0; }
  };
  Counter counter;
  EXPECT_EQ(pool.enqueue(&Counter::add, &counter, 5).get(), 5);
  EXPECT_EQ(pool.enqueue(&Counter::add, &counter, 2).get(), 7);
  pool.enqueue(&Counter::reset, &counter).get();
  EXPECT_EQ(counter.value, 0);
  EXPECT_EQ(pool.enqueue([calls = 0]() mutable { return ++calls; }).get(), 1);
  EXPECT_EQ(pool.enqueue([total = 1](int amount) mutable { return total += amount; }, 41).get(), 42);
}
