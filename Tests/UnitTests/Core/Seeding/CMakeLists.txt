add_unittest(BinnedGroup BinnedGroupTests.cpp)
add_unittest(BroadTripletSeedFilter BroadTripletSeedFilterTests.cpp)
add_unittest(EstimateTrackParamsFromSeed EstimateTrackParamsFromSeedTest.cpp)
add_unittest(HoughTransformTest HoughTransformTest.cpp)
add_unittest(AdaptiveHoughTransformTest HoughAccumulatorSectionTest.cpp)
add_unittest(StrawLineResiduals StrawLineResidualTest.cpp)
add_unittest(SphericalSpacePointGrid SphericalSpacePointGridTests.cpp)
add_unittest(GbtsSeeding GbtsSeedingTests.cpp)
add_unittest(SpacePointKalmanFilter SpacePointKalmanFilterTests.cpp)
add_unittest(SpacePointGridPhiBinning SpacePointGridPhiBinningTests.cpp)
add_unittest(SortByCotTheta SortByCotThetaTests.cpp)
add_unittest(DoubletSeedFinder DoubletSeedFinderTests.cpp)
add_unittest(CompSpacePointFitPlane CompSpacePointFitPlaneTests.cpp)
add_unittest(GlobalPatternFinderAuxiliaries2 GlobalPatternFinderAuxiliaries2Test.cpp)

if(ACTS_BUILD_PLUGIN_ROOT)
    add_unittest(FastStrawLineFitTests FastStrawLineFitTests.cpp)
    add_unittest(StrawLineFitterTest StrawLineFitterTest.cpp)
    add_unittest(StrawLineSeederTest StrawLineSeederTest.cpp)
    add_unittest(GlobalPatternFinderTest GlobalPatternFinderTest.cpp)

    target_link_libraries(
        ActsUnitTestFastStrawLineFitTests
        PRIVATE ROOT::Tree ROOT::RIO
    )
    target_link_libraries(
        ActsUnitTestStrawLineFitterTest
        PRIVATE ROOT::Tree ROOT::RIO ROOT::Hist
    )
    target_link_libraries(
        ActsUnitTestStrawLineSeederTest
        PRIVATE ROOT::Tree ROOT::RIO
    )
    target_link_libraries(
        ActsUnitTestGlobalPatternFinderTest
        PRIVATE ROOT::Tree ROOT::RIO ROOT::Hist
    )

    set_tests_properties(StrawLineFitterTest PROPERTIES LABELS "slow")
endif()
