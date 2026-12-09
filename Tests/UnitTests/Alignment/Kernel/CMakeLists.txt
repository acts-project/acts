set(unittest_extra_libraries Acts::Alignment)

add_unittest(Alignment AlignmentTests.cpp)
acts_mark_heavy_sources(ActsUnitTestAlignment AlignmentTests.cpp)

add_unittest(AlignmentHierarchy HierarchyTests.cpp)
