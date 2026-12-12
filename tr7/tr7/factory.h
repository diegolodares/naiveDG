#ifndef _TR7_FACTORY_H_
#define _TR7_FACTORY_H_
#pragma once


#include <iostream>
#include <stdexcept>
#include <memory>
#include <string>
#include <unordered_map>


//
// Defines the Factory class, a helper base to implement a factory pattern for an abstract class.
//


#ifndef _MSC_VER
#define if_constexpr if constexpr
#else
// in Visual Studio 2015, we do not have the "if constexpr" statement
#define if_constexpr if
#endif


namespace tr7
{
    template<class Base, typename TagType = std::string>
    class Factory
    {
        //
        // Generic non-invasive factory class. To implement the factory pattern (== allocate
        // a class instance from an input tag and its ctor arguments) you'll need to:
        //
        //  a) Define a (typically abstract) base class that specifies an interface for
        //     object manipulation. Represented by template parameter "Base".
        //  b) Define its children, which implement the behaviour.
        //  c) Make the base class inherit PRIVATELY from tr7::Factory<name_of_the_base_class>
        //     (inheritance should be private since tr7::Factory does not have a virtual ctor)
        //     and have it define a public typedef for it, e.g. "using factory = 
        //     tr7::Factory<name_of_the_base_class>".
        //  d) Register the child classes using global tokens to indicate the name we have to 
        //     use to instantiate them, and their ctor arguments.
        //  e) Call name_of_the_base_class::factory::make_child("childname", child_ctor_args...) 
        //     to allocate the desired child.
        //
        // Complete example:
        //
        //  #include "tr7/factory.h"
        //  struct Animal : private tr7::Factory<Animal> { using factory = tr7::Factory<Animal>;
        //                                                 virtual std::string salute() const = 0; 
        //                                                 virtual ~Animal() = default; };
        //
        //  struct Dog : public Animal { Dog(int arg1) {}; std::string salute() const override { return "woof!"; } };
        //  struct Cat : public Animal { Cat(double arg1, char arg2) {}; std::string salute() const override { return "meow!"; } };
        //    
        //  const auto register_Dog = Animal::factory::register_child<Dog, int>("A dog");          // global registration tokens, their only purpose is to indicate 
        //  const auto register_Cat = Animal::factory::register_child<Cat, double, char>("A cat"); // the instantiation-name & ctor arguments of the class. Better 
        //                                                                                         // put them in a .cpp file. Make them global (not static) to avoid
        //                                                                                         // possible compiler-dependent program initialization errors.
        //  int main() 
        //  {
        //      const auto dog = Animal::factory::make_child("A dog", 6);         // dog is a std::unique_ptr<Animal> that owns a Dog object in the heap
        //      const auto cat = Animal::factory::make_child("A cat", 99., 'k');  // cat is a std::unique_ptr<Animal> that owns a Cat object in the heap
        //
        //      std::cout << dog->salute() << '\n';  // "woof!"
        //      std::cout << cat->salute() << '\n';  // "meow!"
        //      return 0;
        //    }
        //
        // NOTE: when ctor arguments are of type std::string, NEVER pass string literals to make_child(), use std::string("string literal")
        //       instead.
        //

    public:

        using tag_type = TagType;

        using product_type = std::unique_ptr<Base>;         // what we return when make_child is called (we can also change it to Base*)

        using receipt_type = char;                          // what we return when someone registers a child type (char is the smallest 
                                                            // cpp type, equivalent to an empty object)

        static constexpr auto log_registrations = false;    // print a message to std::cout when a child class is registered


        template<typename... ChildCtorArgs>
        static product_type make_child(const tag_type &childtag, ChildCtorArgs&&... args)
        {
            const auto c = children_registry().find(childtag);
            if (c != children_registry().cend()) {
                using allocate_child_fcn = product_type(*)(ChildCtorArgs&&...);
                return reinterpret_cast<allocate_child_fcn>(c->second)(std::forward<ChildCtorArgs>(args)...);
            }
            else {
                return product_type{ nullptr };
            }
        }

        template<class Child, typename... ChildCtorArgs>
        static receipt_type register_child(const tag_type &childtag) noexcept(false)
        {
            const auto p = children_registry().emplace(childtag, reinterpret_cast<void *>(allocate_child<Child, ChildCtorArgs&&...>));
            if (!p.second) {
                std::runtime_error excp("tr7::Factory::register_child: childtag cannot be registered more than once.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
            if_constexpr (log_registrations) {
                std::cout << "tr7::Factory::register_child: child class has been registered." << '\n';
            }
            return receipt_type{};
        }

        virtual ~Factory() = default;  // as a precaution


    protected:

        Factory() = default;


    private:

        static auto& children_registry()
        {
            // holds function ptrs to the ctors
            static std::unordered_map<tag_type, void *> _children_registry;
            return _children_registry;
        }

        template<class Child, typename... ChildCtorArgs>
        static product_type allocate_child(ChildCtorArgs&&... args) 
#ifndef _MSC_VER
            noexcept(false)
#endif
        {
#ifndef _MSC_VER
            if_constexpr (std::is_same<product_type, std::unique_ptr<Base>>::value) {
                return std::make_unique<Child>(std::forward<ChildCtorArgs>(args)...);
            }
            else if (std::is_same<product_type, Base *>::value) {
                return new Child(std::forward<ChildCtorArgs>(args)...);
            }
            else {
                // adding a static_assert here would be ill-formed, we'll write an exception instead
                std::runtime_error excp("tr7::Factory::allocate_child: specify a way of allocating an object to get the defined product_type.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
#else
            // in Visual Studio 2015 we do not have if constexpr... make sure this
            // function returns the adequate type for the defined product_type
            // return new Child(std::forward<ChildCtorArgs>(args)...);
            return std::make_unique<Child>(std::forward<ChildCtorArgs>(args)...);
#endif

        }


    };


}


// macro cleanup
#undef if_constexpr


#endif